source "https://rubygems.org"

# Loaded in *every* environment so that ENV vars from a `.env` file are
# available before Rails reads `config/database.yml`. Production reads `.env`
# from the application root, which Capistrano links from `shared/.env`. Real
# secrets must live in that shared file (not in the repo).
gem "dotenv-rails"

# Bundle edge Rails instead: gem "rails", github: "rails/rails", branch: "main"
gem "rails", "~> 8.0.5"
# The modern asset pipeline for Rails [https://github.com/rails/propshaft]
gem "propshaft"
# Bundle JS with esbuild [https://github.com/rails/jsbundling-rails]
gem "jsbundling-rails"
# Bundle CSS with Tailwind [https://github.com/rails/cssbundling-rails]
gem "cssbundling-rails"
# Use postgresql as the database for Active Record
gem "pg", "~> 1.1"
# MySQL
gem "mysql2"
# Use the Puma web server [https://github.com/puma/puma]
gem "puma", ">= 5.0"
# Hotwire's SPA-like page accelerator [https://turbo.hotwired.dev]
gem "turbo-rails"
# Hotwire's modest JavaScript framework [https://stimulus.hotwired.dev]
gem "stimulus-rails"

# Authentication
gem "devise"

# Background jobs
gem "sidekiq"
gem "redis"
gem "sidekiq-cron"

# HTTP client for Python microservice communication
gem "faraday"
# CORS support for API consumers
gem "rack-cors"
# ZIP genome uploads (e.g. an NCBI `datasets download` archive) — see
# Api::JobsController#extract_genome_from_zip
gem "rubyzip", "~> 2.3", require: false
# Focused rate limiting for public job submissions
gem "rack-attack", "~> 6.7"

# Business intelligence / dashboards (mounted at /blazer)
gem "blazer"

# Windows does not include zoneinfo files, so bundle the tzinfo-data gem
gem "tzinfo-data", platforms: %i[ windows jruby ]

# Use the database-backed adapters for Rails.cache and Action Cable
gem "solid_cache"
gem "solid_cable"

# Reduces boot times through caching; required in config/boot.rb
gem "bootsnap", require: false

# Add HTTP asset caching/compression and X-Sendfile acceleration to Puma
gem "thruster", require: false

# Deployment via Capistrano
group :development do
  gem "web-console"
  gem "capistrano", "~> 3.19", require: false
  gem "capistrano-rails", require: false
  gem "capistrano-rbenv", require: false
  gem "capistrano-bundler", require: false
  gem "capistrano3-puma", "~> 8.0", require: false
  gem "capistrano-sidekiq", "~> 3.0", require: false
  gem 'ed25519'
  gem 'bcrypt_pbkdf'
end

group :development, :test do
  gem "debug", platforms: %i[ mri windows ], require: "debug/prelude"
  gem "brakeman", require: false
  gem "rubocop-rails-omakase", require: false
  gem "rspec-rails"
  gem "factory_bot_rails"
  gem "capybara"
end
