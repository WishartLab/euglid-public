# COPY a batch of rows into a table, through staging, with the same conflict
# behaviour `insert_all` gives (F15).
#
# **Measured before it was written.** A 300,000-record synthetic trio ingests in
# 186s on the dev host — 56 minutes extrapolated to a 5.3M-variant trio, against
# the 64 minutes recorded before the Postgres tuning landed. Instrumenting every
# statement put 74s of that in the database (variant_calls 44.5s, run_variants
# 16.6s, alleles 9.9s) and 112s in Ruby, and the Ruby half is not parsing: reading
# and splitting the whole file is 3.0s and hashing 300,000 alleles is 1.2s. It is
# `insert_all` building multi-thousand-row INSERT statements — quoting and casting
# every value through Arel. COPY removes both halves at once, and measured
# head-to-head on 200,000 run_variants it is 2.4x: 15,530 rows/s against 36,786.
#
# **Why staging rather than COPY straight into the table.** COPY has no
# `ON CONFLICT`. Every caller here needs one — alleles are global and deduplicated
# by hash, and a re-ingest of the same run must not double its rows. So the batch
# is copied into a session-temporary table with exactly the columns being written,
# and moved across with a single `INSERT … SELECT … ON CONFLICT DO NOTHING`. The
# temp table is created once per session per column set and truncated per batch.
#
# **Text format, escaped here rather than by Ruby's CSV writer.** CSV is the safer
# default and this used it first: the writer handles quoting, and its nil-versus-
# empty-string rule maps exactly onto PostgreSQL's. It is also, measured, the most
# expensive thing in the write path — `CSV.generate_line` once per row, one and a
# half million times per trio, spending most of what COPY was meant to save. Text
# format needs four characters escaped and a NULL sentinel, which is a small total
# transformation, and `bulk_copy_spec` round-trips every one of them. That spec is
# what makes this acceptable; without it, an unescaped tab is silent corruption
# rather than an error.
#
# The nil distinction is not cosmetic: `zygosity` NULL means chrM, where the
# pipeline deliberately declines to assert one, and an empty string there would
# read as a value somebody wrote.
class BulkCopy
  # Below this, the round trip to create and truncate a staging table costs more
  # than the statement it saves. The ingest's batches are 2,000; a spec's are three.
  MIN_ROWS = 250

  class << self
    # Drop-in for `Model.insert_all(rows, unique_by:)`, returning the number of
    # rows offered. `unique_by` takes a column or list of columns, not an index
    # name: the conflict target has to be written into SQL here, and resolving an
    # index name to its columns is Rails' job, not this class's. A caller with an
    # index name should keep using insert_all.
    def insert_all(model, rows, unique_by:)
      return 0 if rows.blank?

      if rows.size < MIN_ROWS || unique_by.is_a?(String)
        model.insert_all(rows, unique_by: unique_by)
        return rows.size
      end
      new(model, unique_by: unique_by).call(rows)
    end

    # COPY straight into the table, with no staging table and no conflict clause.
    # For rows that cannot already be there: an ingest's run_variants and
    # variant_calls belong to a run created by that same ingest, and the ingester
    # drops a repeated allele before it gets here. A row that conflicts anyway
    # raises the unique violation and fails the batch, which is the right failure
    # for a guarantee that turned out false.
    #
    # Measured on the Han trio's first 100,000 records on production (2026-10-30):
    # the two tables took 32 s through staging and 22 s this way. The staging
    # route writes each row twice, once into the temp table and once on the
    # INSERT … SELECT, and checks a conflict that cannot happen.
    def copy!(model, rows)
      return 0 if rows.blank?

      new(model, unique_by: []).copy_direct(rows)
    end
  end

  def copy_direct(rows)
    copy_into(quoted_table, rows.first.keys.map(&:to_s), rows)
    rows.size
  end

  def initialize(model, unique_by:)
    @model = model
    @conflict = Array(unique_by).map(&:to_s)
  end

  def call(rows)
    columns = rows.first.keys.map(&:to_s)
    staging = staging_table!(columns)

    connection.execute("TRUNCATE #{staging}")
    copy_into(staging, columns, rows)
    connection.execute(<<~SQL.squish)
      INSERT INTO #{quoted_table} (#{quote_columns(columns)})
      SELECT #{quote_columns(columns)} FROM #{staging}
      ON CONFLICT (#{quote_columns(@conflict)}) DO NOTHING
    SQL
    rows.size
  end

  private

  def connection = @model.connection
  def quoted_table = connection.quote_table_name(@model.table_name)
  def quote_columns(names) = names.map { |c| connection.quote_column_name(c) }.join(", ")

  # One temp table per column set, because a caller whose rows gain a column would
  # otherwise COPY into a table shaped for the previous batch. `AS SELECT … WITH NO
  # DATA` takes the target's own column types, so nothing here has to know them.
  def staging_table!(columns)
    digest = Digest::SHA256.hexdigest(columns.sort.join(","))[0, 10]
    name = "bulk_copy_#{@model.table_name}_#{digest}"
    connection.execute(<<~SQL.squish)
      CREATE TEMP TABLE IF NOT EXISTS #{name} AS
      SELECT #{quote_columns(columns)} FROM #{quoted_table} WITH NO DATA
    SQL
    name
  end

  def copy_into(table, columns, rows)
    keys = columns.map(&:to_sym)
    raw = connection.raw_connection
    raw.copy_data("COPY #{table} (#{quote_columns(columns)}) FROM STDIN") do
      rows.each do |row|
        raw.put_copy_data(keys.map { |k| encode(row[k]) }.join("\t") << "\n")
      end
    end
  end

  # COPY's text format, escaped by hand.
  #
  # This was CSV first, and CSV is the safer default — Ruby's writer handles
  # quoting and its nil-versus-empty-string rule matches PostgreSQL's exactly. It
  # is also the single most expensive thing in the write path: `CSV.generate_line`
  # runs once per row, one and a half million times per trio, and measured as most
  # of the Ruby time the COPY was supposed to save.
  #
  # Text format needs exactly four characters escaped and a sentinel for NULL.
  # That is a small, total transformation, and it is only acceptable because
  # bulk_copy_spec round-trips every one of them — tab, newline, carriage return,
  # backslash — plus quotes, commas, non-ASCII, and NULL against empty string. The
  # spec is what makes the fast path safe; without it this would be the silent
  # corruption the comment at the top warns about.
  NULL = "\\N".freeze
  ESCAPES = { "\\" => "\\\\", "\t" => "\\t", "\n" => "\\n", "\r" => "\\r" }.freeze
  NEEDS_ESCAPE = /[\\\t\n\r]/

  def encode(value)
    case value
    when nil         then NULL
    when true        then "t"
    when false       then "f"
    when Integer, Float then value.to_s
    when Hash, Array then escape(value.to_json)
    when Time, DateTime, ActiveSupport::TimeWithZone then value.utc.iso8601(6)
    else escape(value.to_s)
    end
  end

  def escape(text) = text.match?(NEEDS_ESCAPE) ? text.gsub(NEEDS_ESCAPE, ESCAPES) : text
end
