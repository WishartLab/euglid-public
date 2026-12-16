# Grows the primary database pool to at least `size` connections.
#
# database.yml sizes the pool from RAILS_MAX_THREADS, which is Puma's thread
# count. The Sidekiq process (every capsule's threads) and parallel rake runs
# have more threads than that, and a gene ingest keeps its connection for a
# whole genome's transaction, so they call this before starting their threads.
# Re-establishing drops the existing pool: call it before other threads hold
# connections, never inside a transaction.
module DatabasePool
  def self.ensure_at_least!(size)
    pool = ActiveRecord::Base.connection_pool
    return pool.size if pool.size >= size

    config = ActiveRecord::Base.connection_db_config.configuration_hash
    ActiveRecord::Base.establish_connection(config.merge(pool: size))
    ActiveRecord::Base.connection_pool.size
  end
end
