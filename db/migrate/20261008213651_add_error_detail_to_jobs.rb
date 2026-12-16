# What went wrong, for us rather than for the submitter.
#
# error_message is what the person who submitted the job reads, so it carries
# only text written for them. A failure nobody anticipated still has a class
# and a message worth keeping; that goes here, where the admin jobs page shows
# it and the job's owner never receives it.
class AddErrorDetailToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :error_detail, :text,
               comment: "Raw diagnostic of the last unanticipated failure (class: message). Admin-only; never sent to the job's owner."
  end
end
