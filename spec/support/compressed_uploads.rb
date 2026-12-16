require "zip"

# Uploads as the forms send them since 2026-11-25: VCFs and genome FASTAs are
# accepted compressed only, as gzip/BGZF or a ZIP holding the one file.
module CompressedUploads
  # `content` is a Pathname to read or the bytes themselves.
  def gzip_upload(content, original_filename:)
    bytes = content.is_a?(Pathname) ? File.binread(content) : content
    Rack::Test::UploadedFile.new(StringIO.new(ActiveSupport::Gzip.compress(bytes)), "application/gzip",
                                 original_filename: original_filename)
  end

  # entries: { "path/in/archive.vcf" => bytes }
  def zip_upload(entries, original_filename:)
    buffer = Zip::OutputStream.write_buffer do |zip|
      entries.each do |name, body|
        zip.put_next_entry(name)
        zip.write(body)
      end
    end
    Rack::Test::UploadedFile.new(StringIO.new(buffer.string), "application/zip", original_filename: original_filename)
  end
end

RSpec.configure { |config| config.include CompressedUploads, type: :request }
