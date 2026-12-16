-- =============================================================================
-- dedup_genes.sql
-- =============================================================================
-- Standalone, resumable de-duplication of the `genes` table for running
-- directly with psql ON THE DATABASE SERVER (no Rails / tunnel dependency).
--
-- A "duplicate" = another gene row sharing the same
-- (genome_id, transcript_accession). Genes with a NULL transcript_accession are
-- left untouched. Keeper = richest / most-recently-updated row, tie-broken by
-- lowest id. This matches the natural key the ingester now dedups on and the
-- partial unique index created at the end (and by the Rails migration
-- 20260609120000_add_unique_index_to_genes_transcript_accession.rb).
--
-- All scratch state lives in a dedicated `dedup` schema (a REAL table +
-- procedure, NOT temp objects) so the run survives a dropped psql session and
-- is resumable. The schema is dropped on successful completion.
--
-- Requires PostgreSQL 11+ (procedures with COMMIT / transaction control).
--
-- ---------------------------------------------------------------------------
-- BEFORE YOU RUN (operational checklist):
--   1. Confirm a backup dump predates this run AND is restorable.
--   2. PAUSE gene ingestion (Sidekiq reference/file/vcf jobs). The keeper map is
--      a snapshot; genes inserted mid-run won't be deduped, and a new duplicate
--      can make the final CREATE UNIQUE INDEX fail. "Low traffic" is not enough
--      — you want zero gene inserts for the duration.
--   3. Run inside tmux/screen so a dropped SSH session can't kill it.
--
-- USAGE (on the DB host — connect to the LOCAL Postgres, not the app tunnel;
-- adjust host/port/user/dbname to match this box, e.g. shared/config/database.yml):
--   psql "host=/var/run/postgresql dbname=euglid_production user=euglid" \
--        -v batch_size=50000 -f dedup_genes.sql
--
-- RESUME (if interrupted at any point): just re-run the exact same command.
--   The script is idempotent — it rebuilds the keeper map from whatever genes
--   remain, re-points children (a no-op for rows already moved), continues the
--   batched delete, and skips work already done (IF NOT EXISTS on indexes).
--   Fast path (skip the ~map-rebuild): the map + procedure persist in the
--   `dedup` schema until success, so you can first drain remaining deletes with
--     CALL dedup.delete_genes(50000);
--   then re-run the file to finish (VACUUM + unique index).
--
-- TUNING: maintenance_work_mem / work_mem below are set per-session to speed the
-- big window sort and the index builds. Adjust to this server's RAM.
-- =============================================================================

\set ON_ERROR_STOP on
\if :{?batch_size}
\else
  \set batch_size 50000
\endif

-- Per-session memory. Safe (single session); lower if the box is RAM-constrained.
SET maintenance_work_mem = '1GB';   -- CREATE INDEX / VACUUM
SET work_mem             = '512MB'; -- the keeper-map window sort + remap joins

-- ---------------------------------------------------------------------------
-- [0/8] Index the unindexed FK on gene_metabolites.gene_id.
--   gene_metabolites.gene_id -> genes is ON DELETE CASCADE but has NO index
--   (only rhea_id is indexed). Without this, every gene DELETE fires the cascade
--   RI trigger per row and SEQ-SCANS gene_metabolites — pathologically slow over
--   tens of millions of deletes. This index turns each cascade check into an
--   index probe and also speeds the re-point UPDATE below. CONCURRENTLY = no
--   write lock. (Worth keeping permanently; see the companion Rails migration.)
-- ---------------------------------------------------------------------------
\echo '== [0/8] Ensuring index on gene_metabolites(gene_id) =='
CREATE INDEX CONCURRENTLY IF NOT EXISTS index_gene_metabolites_on_gene_id
  ON gene_metabolites (gene_id);

CREATE SCHEMA IF NOT EXISTS dedup;

-- ---------------------------------------------------------------------------
-- [1/8] Build the keeper map: dup_id -> keeper_id, one keeper per
--   (genome_id, transcript_accession). Full scan + window sort of genes.
--   FIRST_VALUE over the default frame returns the top-ranked row of each
--   partition (stable). Keeper/dup id sets are disjoint (a row is either the
--   keeper of its group or a dup), which the interaction remap below relies on.
-- ---------------------------------------------------------------------------
\echo '== [1/8] Building keeper map (dedup.gene_dedup_map) — scans all genes =='
DROP TABLE IF EXISTS dedup.gene_dedup_map;

CREATE TABLE dedup.gene_dedup_map AS
WITH ranked AS (
  SELECT id,
         FIRST_VALUE(id) OVER (
           PARTITION BY genome_id, transcript_accession
           ORDER BY gene_placed DESC,
                    (uniprot_accession   IS NOT NULL) DESC,
                    (protein_sequence    IS NOT NULL) DESC,
                    (nucleotide_sequence IS NOT NULL) DESC,
                    updated_at DESC,
                    id ASC
         ) AS keeper_id
  FROM genes
  WHERE transcript_accession IS NOT NULL
)
SELECT id AS dup_id, keeper_id
FROM ranked
WHERE id <> keeper_id;

CREATE INDEX ON dedup.gene_dedup_map (dup_id);
ANALYZE dedup.gene_dedup_map;

\echo '== Duplicate rows queued for deletion: =='
SELECT count(*) AS dup_rows, count(DISTINCT keeper_id) AS keeper_groups
FROM dedup.gene_dedup_map;

-- ---------------------------------------------------------------------------
-- [2/8] gene_metabolites: re-point at the keeper, then prune logical dupes.
--   No unique constraint exists here, so update-then-dedup is safe (it can't
--   transiently violate anything). The dedup keeps the lowest id per
--   (gene_id, metabolite_id, rhea_id).
-- ---------------------------------------------------------------------------
\echo '== [2/8] Re-pointing gene_metabolites at keepers =='
UPDATE gene_metabolites gm
SET gene_id = m.keeper_id
FROM dedup.gene_dedup_map m
WHERE gm.gene_id = m.dup_id;

DELETE FROM gene_metabolites gm
USING (
  SELECT id,
         ROW_NUMBER() OVER (
           PARTITION BY gene_id, metabolite_id, rhea_id
           ORDER BY id
         ) AS rn
  FROM gene_metabolites
) d
WHERE gm.id = d.id AND d.rn > 1;

-- ---------------------------------------------------------------------------
-- gene_interactions has TWO constraints the remap must respect:
--   * CHECK gene_interactions_no_self_loops (source_gene_id <> target_gene_id)
--   * UNIQUE idx_gene_interactions_edge_unique (source, target, source_db)
-- So we PRUNE would-be violations FIRST (against the mapped values), THEN
-- re-point. (Both source_gene_id and target_gene_id are already indexed, so
-- their cascade deletes / updates are fine.)
-- ---------------------------------------------------------------------------

-- [3/8] Drop edges that would become self-loops after remap.
\echo '== [3/8] Pruning would-be self-loop gene_interactions =='
DELETE FROM gene_interactions gi
USING (
  SELECT gi2.id,
         COALESCE(ms.keeper_id, gi2.source_gene_id) AS ns,
         COALESCE(mt.keeper_id, gi2.target_gene_id) AS nt
  FROM gene_interactions gi2
  LEFT JOIN dedup.gene_dedup_map ms ON ms.dup_id = gi2.source_gene_id
  LEFT JOIN dedup.gene_dedup_map mt ON mt.dup_id = gi2.target_gene_id
) x
WHERE gi.id = x.id AND x.ns = x.nt;

-- [4/8] Drop edges that would collide on (source, target, source_db), keep lowest id.
\echo '== [4/8] Pruning would-be duplicate-edge gene_interactions =='
WITH mapped AS (
  SELECT gi.id,
         ROW_NUMBER() OVER (
           PARTITION BY COALESCE(ms.keeper_id, gi.source_gene_id),
                        COALESCE(mt.keeper_id, gi.target_gene_id),
                        gi.source_db
           ORDER BY gi.id
         ) AS rn
  FROM gene_interactions gi
  LEFT JOIN dedup.gene_dedup_map ms ON ms.dup_id = gi.source_gene_id
  LEFT JOIN dedup.gene_dedup_map mt ON mt.dup_id = gi.target_gene_id
)
DELETE FROM gene_interactions gi
USING mapped
WHERE gi.id = mapped.id AND mapped.rn > 1;

-- [5/8] Re-point surviving edges at the keepers (safe after pruning above).
\echo '== [5/8] Re-pointing gene_interactions at keepers =='
UPDATE gene_interactions gi
SET source_gene_id = m.keeper_id
FROM dedup.gene_dedup_map m
WHERE gi.source_gene_id = m.dup_id;

UPDATE gene_interactions gi
SET target_gene_id = m.keeper_id
FROM dedup.gene_dedup_map m
WHERE gi.target_gene_id = m.dup_id;

-- ---------------------------------------------------------------------------
-- [6/8] Delete duplicate gene rows in committed batches (gentle on WAL/locks).
--   Resumable: each batch removes its ids from the map and commits, so a
--   re-CALL continues where it left off. The procedure lives in the `dedup`
--   schema (not pg_temp), so it survives a dropped session — reconnect and
--   `CALL dedup.delete_genes(50000);` to continue without rebuilding the map.
-- ---------------------------------------------------------------------------
\echo '== [6/8] Deleting duplicate gene rows in batches =='
CREATE OR REPLACE PROCEDURE dedup.delete_genes(p_batch int)
LANGUAGE plpgsql AS $$
DECLARE
  v_ids   bigint[];
  v_total bigint := 0;
BEGIN
  LOOP
    SELECT array_agg(dup_id) INTO v_ids
    FROM (SELECT dup_id FROM dedup.gene_dedup_map ORDER BY dup_id LIMIT p_batch) s;

    EXIT WHEN v_ids IS NULL;

    DELETE FROM genes                 WHERE id     = ANY(v_ids);
    DELETE FROM dedup.gene_dedup_map  WHERE dup_id = ANY(v_ids);

    v_total := v_total + array_length(v_ids, 1);
    COMMIT;
    RAISE NOTICE 'deleted % duplicate gene rows so far...', v_total;
  END LOOP;

  RAISE NOTICE 'done: % duplicate gene rows deleted.', v_total;
END;
$$;

CALL dedup.delete_genes(:batch_size);

-- ---------------------------------------------------------------------------
-- [7/8] Reclaim dead-tuple space FOR REUSE and refresh planner stats.
--   NOTE: plain VACUUM does NOT shrink the table file on disk (it marks pages
--   reusable for future inserts). After deleting ~75% of rows the heap stays
--   the same size on disk. If you must return space to the OS, use pg_repack
--   (online) — NOT VACUUM FULL, which takes an ACCESS EXCLUSIVE lock.
-- ---------------------------------------------------------------------------
\echo '== [7/8] VACUUM (ANALYZE) genes =='
VACUUM (ANALYZE) genes;

-- ---------------------------------------------------------------------------
-- [8/8] Enforce the natural key so dups can't recur. CONCURRENTLY (no write
--   lock); must run outside a transaction (this script is autocommit). If any
--   duplicate still exists — e.g. ingestion wasn't paused and inserted one —
--   this FAILS and leaves an INVALID index. Recovery: DROP that index, find the
--   offending (genome_id, transcript_accession), re-run this file.
-- ---------------------------------------------------------------------------
\echo '== [8/8] Creating partial unique index =='
CREATE UNIQUE INDEX CONCURRENTLY IF NOT EXISTS
  index_genes_on_genome_id_transcript_accession_unique
  ON genes (genome_id, transcript_accession)
  WHERE transcript_accession IS NOT NULL;

-- Success: tear down all scratch state.
\echo '== Cleanup: dropping dedup work schema =='
DROP SCHEMA IF EXISTS dedup CASCADE;

-- ---------------------------------------------------------------------------
-- Verification
-- ---------------------------------------------------------------------------
\echo '== Verify: genes remaining (should equal the keeper count) =='
SELECT count(*) AS genes_remaining FROM genes;

\echo '== Verify: remaining duplicate groups (expect 0 rows) =='
SELECT genome_id, transcript_accession, count(*)
FROM genes
WHERE transcript_accession IS NOT NULL
GROUP BY 1, 2
HAVING count(*) > 1
LIMIT 5;

\echo '== Verify: unique index is valid (expect indisvalid = t) =='
SELECT indisvalid
FROM pg_index
WHERE indexrelid = 'index_genes_on_genome_id_transcript_accession_unique'::regclass;

\echo '== Done. =='
