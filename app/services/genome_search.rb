# Finds genomes by any part of any name they go by: common name, scientific
# name, NCBI's synonyms and other common names (other_names), genus, family and
# accession, all held in the generated genomes.search_text column.
#
# Every word of the query has to appear somewhere. Results are ranked by how
# well the whole query matches one of those names, then built genomes first:
#
#   0  a name is the query             "pea" is one of garden pea's NCBI names
#   1  the query as whole words        pea aphid, pigeon pea
#   2  a name starts with the query    peach, peanut
#   3  a word starts with the query    European peacock
#   4  the words appear anywhere       chickpea, Clupea
#
#   GenomeSearch.call("pisum sativum")   # garden pea, by its former name
class GenomeSearch
  MAX_WORDS = 8
  # The characters POSIX regular expressions give a meaning to.
  REGEX_SPECIAL = /[\\^$.|?*+()\[\]{}]/
  # Ties within a rank sort by the name the result is shown under.
  DISPLAY_NAME_SQL = "lower(coalesce(nullif(genomes.common_name, ''), genomes.species, genomes.genome_name, genomes.accession_number))".freeze

  def self.call(query, limit: 20, scope: Genome.not_suppressed)
    new(query).results(scope, limit)
  end

  def initialize(query)
    @phrase = query.to_s.downcase.squish
    @words = @phrase.split(" ").first(MAX_WORDS)
  end

  def results(scope, limit)
    return scope.none if @phrase.length < 2

    @words.reduce(scope) { |found, word| found.where("genomes.search_text LIKE ?", "%#{like(word)}%") }
          .order(Arel.sql(rank_sql), Arel.sql("COALESCE(genomes.status = 'complete', false) DESC"), Arel.sql(DISPLAY_NAME_SQL))
          .limit(limit)
  end

  private

  # search_text holds one name per line, so a line is a whole name.
  def rank_sql
    Genome.sanitize_sql_array([ <<~SQL.squish, line: "%\n#{like(@phrase)}\n%", re: regex(@phrase) ])
      CASE
        WHEN (E'\\n' || genomes.search_text || E'\\n') LIKE :line THEN 0
        WHEN genomes.search_text ~ ('\\m' || :re || '\\M') THEN 1
        WHEN genomes.search_text ~ ('(^|\\n)' || :re) THEN 2
        WHEN genomes.search_text ~ ('\\m' || :re) THEN 3
        ELSE 4
      END
    SQL
  end

  def like(text)
    Genome.sanitize_sql_like(text)
  end

  def regex(text)
    text.gsub(REGEX_SPECIAL) { |char| "\\#{char}" }
  end
end
