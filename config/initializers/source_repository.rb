# The public source repositories, linked from the footer and the licence page.
# The first holds the backend only, copied from this repository's main branch by
# script/public_backend/sync.sh.
Rails.application.config.x.source_repository_url = "https://github.com/WishartLab/euglid-public".freeze
Rails.application.config.x.map_repository_url = "https://bitbucket.org/wishartlab/cgview-js".freeze

# /validation links a measured run's code hash to its commit. Those commits exist
# only in this repository: the public copy has a history of its own.
Rails.application.config.x.measured_code_url = "https://bitbucket.org/wishartlab/euglid-rails/commits".freeze
