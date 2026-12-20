## How it works

The server looks at the queue every 20 s. When a job is `done` or `failed`, it sends a mail with two
PDFs: `finished-jobs.pdf` (times, runs, the end of the log) and `queue-outlook.pdf` (what each
computer still has to do, and until when, as a rough estimate). Jobs that finish within the same
20 s, or while the mail server was out of reach, share one mail. A cancelled job sends none.
Switching on starts now: jobs that finished earlier are not mailed.

If a mail fails, the server tries again after 5, 15, 30 and then every 60 min, and the reason
stands under State.

## Set up the mail account (once)

Sending needs a mail account with its password. It is set in a terminal, not on this page:

    python3 tools/queue/ucmd_queue.py notify setup

- Gmail: make an app password at myaccount.google.com/apppasswords (2-step verification must be
  on). The normal password does not work.
- The account is tested and saved in `~/.config/ucmd/smtp.toml`, readable only by you. No restart
  is needed.

Then enter the address above, press *Send test mail*, and switch the mails on.

## Look at the PDFs without a mail

    python3 tools/queue/ucmd_queue.py notify report --out FOLDER

## What the estimates are

- A running study: its present speed. A queued one: the speed of its finished runs, else of the
  last studies on the same resource.
- A command job: the median of earlier jobs with the same script, else of all jobs on the CPU or
  GPU (marked *guess*; it can be wrong by several times).
- The order is the workers' own: priority, then submit order, after the jobs it waits for.
