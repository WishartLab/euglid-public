# Seeds/refreshes the annotation_profiles that let EUGLID ingest external annotated
# variant tables. Idempotent — safe to re-run after a format revision.
#
#   bundle exec rake variant_profiles:seed
namespace :variant_profiles do
  desc "Seed/refresh built-in annotation profiles (TCAG ANNOVAR, TCAG CNV)"
  task seed: :environment do
    [ AnnotationProfiles::TcagAnnovar, AnnotationProfiles::TcagCnv ].each do |mod|
      profile = mod.upsert!
      required = Array(profile.mapping["required_columns"])
      # How a header will actually reach this profile. Two different rules are in
      # play — see AnnotationProfile.resolve — and an operator debugging why a file
      # was not recognised needs to know which one applies to it.
      how = required.any? ? "required columns: #{required.join(', ')}"
                          : "signature #{profile.column_signature[0, 12]}…"
      puts "Seeded annotation_profile #{profile.key} v#{profile.version} " \
           "(#{how}, #{profile.mapping['columns'].size} mapped columns)"
    end
  end
end
