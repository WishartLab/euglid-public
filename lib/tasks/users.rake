# User / admin management tasks.
#
# Self-service registration is disabled (see app/models/user.rb), so admin
# accounts are created and promoted from the server console with these tasks.
#
#   bundle exec rake users:create_admin EMAIL=you@example.com [PASSWORD=secret]
#   bundle exec rake users:make_admin   EMAIL=you@example.com
#   bundle exec rake users:revoke_admin EMAIL=you@example.com
#   bundle exec rake users:list_admins
#
# Reviewers are a separate grant: who may record an ACMG assessment against a
# variant (F7). Admin implies reviewer, never the reverse — the point of the
# column is to hand someone the classification panel without also handing them
# Sidekiq, Blazer and every other submitter's data.
#
#   bundle exec rake users:make_reviewer   EMAIL=you@example.com
#   bundle exec rake users:revoke_reviewer EMAIL=you@example.com
#   bundle exec rake users:list_reviewers

namespace :users do
  desc "Create a new admin user. EMAIL=... [PASSWORD=...] (random password generated if omitted)"
  task create_admin: :environment do
    email = ENV["EMAIL"].presence or abort "EMAIL is required"
    password = ENV["PASSWORD"].presence || SecureRandom.base58(20)

    if User.exists?(email: email)
      abort "User #{email} already exists. Use `rake users:make_admin EMAIL=#{email}` to promote them."
    end

    User.create!(email: email, password: password, admin: true)

    puts "Created admin: #{email}"
    puts "Password: #{password}" if ENV["PASSWORD"].blank?
  end

  desc "Promote an existing user to admin. EMAIL=..."
  task make_admin: :environment do
    email = ENV["EMAIL"].presence or abort "EMAIL is required"
    user = User.find_by(email: email) or abort "No user with email #{email}"

    user.update!(admin: true)
    puts "#{email} is now an admin."
  end

  desc "Revoke admin from a user. EMAIL=..."
  task revoke_admin: :environment do
    email = ENV["EMAIL"].presence or abort "EMAIL is required"
    user = User.find_by(email: email) or abort "No user with email #{email}"

    user.update!(admin: false)
    puts "#{email} is no longer an admin."
  end

  desc "List all admin users."
  task list_admins: :environment do
    admins = User.where(admin: true).order(:email).pluck(:email)
    if admins.empty?
      puts "No admin users yet. Create one with `rake users:create_admin EMAIL=...`."
    else
      puts admins
    end
  end

  desc "Grant the reviewer role — may record ACMG assessments. EMAIL=..."
  task make_reviewer: :environment do
    email = ENV["EMAIL"].presence or abort "EMAIL is required"
    user = User.find_by(email: email) or abort "No user with email #{email}"

    user.update!(reviewer: true)
    puts "#{email} may now record variant assessments."
  end

  desc "Revoke the reviewer role. EMAIL=..."
  task revoke_reviewer: :environment do
    email = ENV["EMAIL"].presence or abort "EMAIL is required"
    user = User.find_by(email: email) or abort "No user with email #{email}"

    user.update!(reviewer: false)
    # Said plainly rather than left for someone to discover: revoking the column
    # does not close the door if the account is also an admin, because admin
    # implies reviewer (User#reviewer?).
    if user.admin?
      puts "#{email} no longer holds the reviewer grant, but is an admin — " \
           "admin implies reviewer, so they can still assess. " \
           "Use `rake users:revoke_admin EMAIL=#{email}` as well."
    else
      puts "#{email} can no longer record variant assessments."
    end
  end

  desc "List everyone who may record variant assessments."
  task list_reviewers: :environment do
    # Both grants, because listing only the column would answer the question
    # wrongly: admins can assess too, and an audit of "who classified variants
    # here" that omits them is the kind of list that gets believed.
    rows = User.where(reviewer: true).or(User.where(admin: true)).order(:email)
    if rows.empty?
      puts "Nobody can record assessments yet. Grant one with `rake users:make_reviewer EMAIL=...`."
    else
      rows.each do |user|
        via = user.admin? && !user[:reviewer] ? "  (via admin)" : ""
        puts "#{user.email}#{via}"
      end
    end
  end
end
