# Contact-page messages (FeedbackMessage; docs/RAKE_TASKS.md, "feedback").
namespace :feedback do
  desc "Show Contact-page messages, newest first (LIMIT=20, UNSENT=1 for those not yet emailed)"
  task list: :environment do
    scope = FeedbackMessage.order(created_at: :desc).limit(ENV.fetch("LIMIT", 20).to_i.clamp(1, 1_000))
    scope = scope.unsent if ENV["UNSENT"].present?
    puts "No messages." if scope.none?
    scope.each do |message|
      puts "##{message.id}  #{message.created_at.utc.strftime('%F %H:%M UTC')}  #{message.topic_label}  " \
           "#{message.emailed_at ? 'emailed' : 'NOT emailed'}"
      puts "  From: #{[ message.name, message.email ].compact.join(' / ').presence || 'anonymous'}"
      puts message.body.gsub(/^/, "  ")
      puts
    end
  end

  desc "Email the messages not sent yet, now (after SMTP or FEEDBACK_TO was first set, or after failures)"
  task deliver: :environment do
    abort "Not configured: set FEEDBACK_TO and SMTP_ADDRESS (docs/DEPLOYMENT.md, \"Feedback email\")." unless FeedbackMessage.mail_configured?

    sent = failed = 0
    FeedbackMessage.unsent.order(:created_at).find_each do |message|
      FeedbackDeliveryJob.new.perform(message.id)
      sent += 1
    rescue StandardError => e
      failed += 1
      warn "##{message.id}: #{e.class}: #{e.message}"
    end
    puts "Emailed #{sent} message(s) to #{FeedbackMessage.recipients.size} recipient(s); #{failed} failed."
    exit 1 if failed.positive?
  end

  desc "Show the mail settings and, with SEND=1, email a test message to FEEDBACK_TO"
  task check: :environment do
    smtp = ActionMailer::Base.smtp_settings
    puts "Recipients:  #{FeedbackMessage.recipients.size} (FEEDBACK_TO)"
    puts "From:        #{ApplicationMailer.default[:from].then { |from| from.respond_to?(:call) ? from.call : from }}"
    puts "Delivery:    #{ActionMailer::Base.delivery_method}, #{ActionMailer::Base.perform_deliveries ? 'on' : 'off'}"
    puts "SMTP server: #{smtp[:address] || 'not set'}:#{smtp[:port]}, " \
         "#{smtp[:user_name] ? 'signs in' : 'no sign-in'}"
    puts "Waiting:     #{FeedbackMessage.unsent.count} message(s) not yet emailed"
    abort "Not ready: set FEEDBACK_TO and SMTP_ADDRESS." unless FeedbackMessage.mail_configured?
    next puts("Ready. Run with SEND=1 to email a test message.") if ENV["SEND"].blank?

    test = FeedbackMessage.new(topic: "other", body: "A test message from rake feedback:check.",
                               name: "EUGLID", created_at: Time.current, id: 0)
    FeedbackMailer.received(test).deliver_now
    puts "Sent a test message. Check the inbox (and its spam folder)."
  end
end
