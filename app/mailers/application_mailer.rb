class ApplicationMailer < ActionMailer::Base
  # MAIL_FROM must be an address the SMTP server may send as (docs/DEPLOYMENT.md, "Feedback email").
  default from: -> { ENV.fetch("MAIL_FROM", "EUGLID <noreply@euglid.ca>") }
  layout "mailer"
end
