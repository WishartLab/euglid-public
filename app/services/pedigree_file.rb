# A PED file, which is how the rest of the field states a pedigree (F12).
#
# `samples.family_id`, `sex` and `affected` have been in the schema since it was
# written and only `affected` was ever set, for the proband, and only when a
# phenotype was submitted. Everything else about a family had to be inferred from
# ploidy or from a `ROLES=name:father` argument that could say nothing about who
# was affected or which family a sample belonged to.
#
# **Why PED rather than a wider ROLES syntax.** The six-column PED is what every
# variant tool in this space already reads and every clinical pipeline already
# emits, so a lab that has a pedigree has it in this form. It also carries the one
# thing `ROLES` structurally cannot: parentage as a relation between individuals,
# rather than a label on one. Roles are then *derived* — a sample named as another
# sample's father is the father — instead of being asserted twice and allowed to
# disagree.
#
#     #family  individual  father  mother  sex  phenotype
#     FAM1     HG002       HG003   HG004   1    2
#     FAM1     HG003       0       0       1    1
#     FAM1     HG004       0       0       2    1
#
# **Unknown stays unknown.** PED spells both sex and phenotype with a code for
# "not stated" (0, and -9 for phenotype), and those become nil rather than a
# default. An untested parent of an affected child is exactly the person whose
# status must not be assumed — `affected: false` there would let a de novo call
# rest on a fact nobody established. This is the same rule `affected_for` already
# applies to the proband, extended to the rest of the family.
class PedigreeFile
  class Error < StandardError; end

  MALE = "male".freeze
  FEMALE = "female".freeze
  SEX = { "1" => MALE, "2" => FEMALE }.freeze          # anything else: unknown
  # What a parent's role says about their sex, for a trio that has no PED.
  ROLE_SEX = { Sample::MOTHER => FEMALE, Sample::FATHER => MALE }.freeze
  AFFECTED = { "1" => false, "2" => true }.freeze      # 0 and -9: unknown
  MISSING_PARENT = %w[0 . -9].freeze

  Individual = Data.define(:family_id, :name, :father, :mother, :sex, :affected) do
    def founder? = father.nil? && mother.nil?
  end

  attr_reader :individuals

  def self.load(path)
    raise Error, "no such pedigree file: #{path}" unless File.exist?(path)
    new(File.read(path), source: path)
  end

  def initialize(text, source: nil)
    @source = source
    @individuals = parse(text)
    raise Error, "#{label} contains no individuals" if @individuals.empty?
    validate!
  end

  # { sample_name => { pedigree_role:, family_id:, sex:, affected: } }, ready to
  # merge into a Sample. Only names the file mentions: a VCF column the pedigree
  # does not describe keeps whatever the ingester would have inferred.
  def sample_attributes
    roles = derive_roles
    @individuals.each_with_object({}) do |person, out|
      out[person.name] = {
        pedigree_role: roles[person.name],
        family_id: person.family_id,
        sex: person.sex,
        affected: person.affected
      }.compact
    end
  end

  # Who is the proband, and who are their parents.
  #
  # Derived from parentage rather than declared, because a PED has no "proband"
  # column and the alternative is asking for the same fact twice. The proband is
  # the affected individual with both parents in the file; failing that, the only
  # affected non-founder; failing that, the only non-founder. A file that settles
  # none of these leaves every role nil, which is honest — a cohort of unrelated
  # samples is a real thing to submit and it has no proband.
  def derive_roles
    non_founders = @individuals.reject(&:founder?)
    candidates = non_founders.select { |i| i.affected == true }
    candidates = non_founders if candidates.empty?
    return {} unless candidates.size == 1

    proband = candidates.first
    roles = { proband.name => Sample::PROBAND }
    roles[proband.father] = Sample::FATHER if proband.father
    roles[proband.mother] = Sample::MOTHER if proband.mother

    # Anyone else in the proband's family who shares a parent is a sibling; anyone
    # else in the file is "other" rather than unlabelled, so a filter that asks for
    # a role does not silently skip them.
    @individuals.each do |person|
      next if roles.key?(person.name)
      shares_parent = [ person.father, person.mother ].compact
                        .intersect?([ proband.father, proband.mother ].compact)
      roles[person.name] = shares_parent ? Sample::SIBLING : Sample::OTHER
    end
    roles
  end

  private

  def label = @source ? File.basename(@source) : "pedigree"

  def parse(text)
    text.each_line.filter_map.with_index(1) do |line, number|
      line = line.strip
      next if line.empty? || line.start_with?("#")

      fields = line.split(/\s+/)
      unless fields.size >= 6
        raise Error, "#{label} line #{number}: expected 6 columns, got #{fields.size}"
      end

      family, name, father, mother, sex, phenotype = fields
      Individual.new(
        family_id: family,
        name: name,
        father: MISSING_PARENT.include?(father) ? nil : father,
        mother: MISSING_PARENT.include?(mother) ? nil : mother,
        sex: SEX[sex],
        affected: AFFECTED[phenotype]
      )
    end
  end

  # Refused rather than repaired. A pedigree that contradicts itself is a
  # statement someone has to correct: guessing here would put a wrong parent on a
  # de novo call, which is the one inference this whole pipeline exists to make
  # carefully.
  def validate!
    names = @individuals.map(&:name)
    duplicates = names.tally.select { |_n, count| count > 1 }.keys
    raise Error, "#{label}: #{duplicates.join(', ')} appears more than once" if duplicates.any?

    known = names.to_set
    @individuals.each do |person|
      [ person.father, person.mother ].compact.each do |parent|
        next if known.include?(parent)
        raise Error, "#{label}: #{person.name} names #{parent} as a parent, " \
                     "but #{parent} is not in the file"
      end
      if person.father && person.father == person.mother
        raise Error, "#{label}: #{person.name} has #{person.father} as both parents"
      end
    end

    by_name = @individuals.index_by(&:name)
    @individuals.each do |person|
      father = person.father && by_name[person.father]
      mother = person.mother && by_name[person.mother]
      if father&.sex == FEMALE
        raise Error, "#{label}: #{father.name} is #{person.name}'s father but is recorded female"
      end
      if mother&.sex == MALE
        raise Error, "#{label}: #{mother.name} is #{person.name}'s mother but is recorded male"
      end
    end
  end
end
