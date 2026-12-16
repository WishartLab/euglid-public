class User < ApplicationRecord
  # Open self-service registration is intentionally disabled: signing in grants
  # access to admin tooling (Sidekiq Web, Blazer, /admin). Accounts are created
  # and promoted by an existing admin via `rake users:create_admin` /
  # `rake users:make_admin` (see lib/tasks/users.rake).
  devise :database_authenticatable,
         :recoverable, :rememberable, :validatable

  has_many :jobs, dependent: :nullify

  # May record an ACMG assessment against a variant (F7). A separate grant from
  # `admin`, because the set of people who should be able to restart Sidekiq is
  # not the set of people qualified to classify a variant, and the column exists
  # so a site can hand out the second without the first.
  #
  # Admin implies reviewer, and only in that direction. The alternative — an
  # operator who cannot use the tool they administer — produces a support request
  # every time, and the answer is always "grant it", so the grant is implicit.
  def reviewer? = admin? || self[:reviewer]
end
