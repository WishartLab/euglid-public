# Where a FASTA comparison waits on the pipeline host.
#
# The host's comparison worker takes one comparison at a time, and while one
# waits the host counts the comparisons ahead of it. ReferenceComparisonPollJob
# records that count here, so the status page and the submissions list can show
# a submission's place in the queue instead of pipeline steps that have not
# started.
class AddComparisonQueueAheadToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :comparison_queue_ahead, :integer,
               comment: "Comparisons ahead of this one on the pipeline host while it waits there; null once it starts."
  end
end
