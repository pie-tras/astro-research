# Running the Full Gaia DR4 Survey on Google Cloud (AI Ultra Credits)

> **Note (1 Jan 2027):** **PR #53** (bright-star readout check and updated tables) is **merged on `main` (`8a04e69`)**. Runs launched from `main` already include it; avoid passing `--ref` to a commit older than `8a04e69`, or processed sections will have to be recomputed.

Searching all of Gaia DR4 (with PR #53) downloads **4.7 TB** from ESA and writes **~630 GB** of processed results ([run-manager.md](run-manager.md)). On a Google Cloud Compute Engine Spot VM, internet **ingress is free ($0.00, unlimited)**, and the full run fits inside a single month of **Google AI Ultra** Google Cloud developer credits (**$40/month** on AI Ultra 5x, **$100/month** on AI Ultra 20x) — provided you copy home only the compact export instead of the raw 630 GB store.

## Cost and network budget

All rates are indicative December 2026 GCP Spot/Standard rates; verify current regional SKU rates in the Cloud Console before launching a multi-day run.

| Component | Configuration | Typical cost | Notes |
| --- | --- | ---: | --- |
| ESA -> GCP download (4.7 TB) | Internet ingress | **$0.00** | Unlimited free ingress on GCP; `europe-north1` / `europe-west1` sit close to ESA |
| Compute (`./survey full`, CPU-only) | `e2-highcpu-16` Spot (`europe-north1-a`, ~6 days) | **~$20-$25** | `~$0.14/hr` Spot (`--gpu off`); `europe-west1` is `~$0.23/hr` (`~$34` total) |
| Faster CPU alternative | `c3-highcpu-22` Spot (`us-central1-a`, ~3-4 days) | **~$25-$33** | Faster AVX-512 SIMD (`~$0.33/hr` Spot, 44 GB RAM); **requires `--disk-type pd-balanced`** (adds ~$10-$12 disk over ~4 days) |
| Persistent data disk (1 week) | 800 GB `pd-standard` (`$0.04/GB-mo`) | **~$7-$8** | `auto-delete=no` preserves finished sections across Spot preemptions; `pd-standard` works on `e2`/`n2` (not `c3`/`c4`/`n4`) |
| Optional `changes` pass (1.5 TB) | Same VM after `survey full` (~5-6 h, 0.4 GB output) | **< $1** | Searches changing eclipses, vanished stars, and lasting steps ([changes.md](changes.md)) |
| Downloading results home | Compact `.tar` (~0.35-12.5 GB) + `bright-stars.csv` | **$0.00** | **Standard Tier** networking includes **200 GiB/mo free** internet egress |
| Optional full-store archive | Same-region Cloud Storage Standard (`630 GB`) | **~$13/mo** | In-region VM -> GCS copy is $0.00 (`$12.60/mo` Standard, `~$6.30/mo` Nearline) |
| **Total for 100% of Gaia DR4** | **1-week Spot run + compact export** | **~$30-$40** | Fits inside 1 month of AI Ultra 5x ($40) or 20x ($100) credits |

* **With a GPU:** choose a `g2` machine (NVIDIA L4) and the script installs the driver; see [Move a run to a faster machine](#move-a-run-to-a-faster-machine).
* **Machine and disk compatibility:** `c3`/`c3d` machines do **not** support `pd-standard` (pass `--disk-type pd-balanced`); `c4`/`n4` machines require `--disk-type hyperdisk-balanced`. The runner validates this before creating any cloud resources.

## Before you launch

1. **Use `main` (or a commit at/after `8a04e69`, PR #53)** so the bright-star readout check is included from the start.
2. **Claim your Google AI Ultra GCP credits:** Sign in to Google AI Studio (or Google Developer Program *My Benefits*) with your AI Ultra account, link your Cloud Billing account, and check **"Auto-apply future Google Developer Program credits"**. Each monthly grant lasts 12 months.
3. **On the Free Trial, use 8 vCPUs:** a trial account can run 8 vCPUs at once, has no GPUs and cannot ask for more. Use `--machine e2-highcpu-8 --threads 8`, and raise the
   time limits, because the defaults are for 16 vCPUs: `--max-hours 8` for the 1% test (about 3 hours with setup) and `--max-hours 360` for the full run (about 11 to 14 days, $32-$37 with
   the disk). Estimated from 6 files on another machine, 224 thread-seconds each; the test shows the real speed. The trial's $300 credit lasts 90 days. Copy the export home before
   it ends, because Google deletes a trial's resources 30 days later unless you upgrade.
4. **Set a billing budget alert** (e.g., at $25 / $40 / $80) in Cloud Billing before starting.
5. **Avoid downloading the raw 630 GB `store/` over internet egress:** Standard Tier gives 200 GiB/mo free; pulling all 630 GB over the internet would cost **~$33** (vs. ~$16-$20 for the earlier 420 GB store). Always run [scripts/share_gaia.sh](../scripts/share_gaia.sh), `python/bright_stars.py`, [quiet_dips.py](../python/quiet_dips.py), or `changes` **on the VM**, and copy home only the compact exported `.tar` and `bright-stars.csv` (**$0.00** inside the 200 GiB free tier).

## Built-in cost safeguards and lifecycle

[scripts/gcp_gaia_run.sh](../scripts/gcp_gaia_run.sh) layers three independent guards so a stalled, crashed, or completed VM cannot silently burn credits:

1. **Hard non-resetting VM wall-clock deadline (`--termination-time`):** `create` passes `--provisioning-model=SPOT --instance-termination-action=STOP --termination-time=<UTC>` (defaults: `--max-hours 4` for `test`, `192` [8 days] for `full`, `12` for `changes`; `0` disables). Unlike `--max-run-duration` — which resets to its full length every time a Spot VM stops and restarts — `--termination-time` is a fixed UTC timestamp enforced by Compute Engine across all preemptions and restarts. If the deadline has passed when you later boot the VM to fetch results, run `scripts/gcp_gaia_run.sh start --extend-hours 4`.
2. **Terminal power-off, bounded retries, and halt marker:**
   * `survey` exit codes **`0`** (done), **`3`** (`--hours` reached or `< 20 GB` free disk), **`4`** (finished with failed sections), and **`5`** (unusual self-check results) run post-processing, upload to GCS (if configured), write `/mnt/gaia/.runner-halt`, and run `systemctl poweroff`.
   * Unexpected crashes (e.g. exit **`1`**) retry up to **5** times (`RestartSec=30`), then perform a best-effort GCS sync, write `/mnt/gaia/.runner-halt`, and power off.
   * First-boot setup sets `HOME=/root`, tries every step that needs the network or Ubuntu's package locks for about 10 minutes, switches to Ubuntu's main package servers if Google's regional mirror fails, and powers off if a step still fails.
   * Signal stops (`SIGINT`/`SIGTERM` on Spot preemption or `stop`) exit cleanly **without** writing `.runner-halt`, so the run remains resumable.
   * Because `/mnt/gaia/.runner-halt` tells `gaia-survey-runner.sh` to exit `0` **without powering off**, booting a finished VM with `scripts/gcp_gaia_run.sh start` leaves it quietly up while you run `status`, `export`, or `upload-gcs`. To continue an incomplete run after fixing an issue (e.g. after `--hours`), run `scripts/gcp_gaia_run.sh resume`.
3. **Same-region GCS guard, periodic backups, and protected disk deletion:**
   * Passing `--gcs-bucket gs://BUCKET/PREFIX` (or running `upload-gcs`) checks that the bucket's location matches the VM's region (`${ZONE%-*}`) and refuses cross-region or multi-region buckets unless `--allow-cross-region` is set.
   * When `--gcs-bucket` is set, a `systemd` timer (`gaia-sync.timer`) syncs progress every **3 hours** (`--sync-hours 3`; `0` disables periodic sync and uploads only at the end).
   * Every GCS upload retries up to 3 times with verification recorded in `/mnt/gaia/.runner-state` (`UPLOAD_STATUS=ok|failed`) and displayed by `status`.
   * `scripts/gcp_gaia_run.sh delete --delete-disk` **refuses** to delete the persistent data disk unless a verified GCS upload or local export is confirmed (pass `--force` to override).

## Move a run to a faster machine

The period search takes nearly all the time, so a GPU or newer processors help, and a faster connection does not. Copy the data disk and start a new machine on the copy. The finished files, their
settings and the commit go along, and the old machine and its disk stay as they are until you delete them. **The GPU machine is measured: 2.2 s per file on 2 January 2027, against 26 s on
`e2-highcpu-16`.** The C4 has not been tried, so its time is an estimate. Both are for 28,000 files.

| Machine | Zone | Time | Cost with disk |
| --- | --- | --- | --- |
| `g2-standard-8`, one NVIDIA L4, `--on-demand` (~$0.90/h) | `europe-west4-c` or `-b` | about 18 hours | ~$20 |
| `c4-highcpu-32`, Spot (~$0.43/h) | `europe-north1-a` | 2.5 to 4 days | ~$35 to $55 |

**Limits to check first** ([quotas page](https://console.cloud.google.com/iam-admin/quotas)): "GPUs (all regions)" and "NVIDIA L4 GPUs" in `europe-west4` must be at least 1. The 800 GB `pd-balanced` disk
counts toward "Persistent Disk SSD (GB)" in its region, which needs at least 830. For the C4, its own processor limit in `europe-north1` must be at least 32, and there is a limit for Hyperdisk Balanced. A Free Trial account gets no GPU.

**Look for a free GPU before you copy the disk.** A disk stays in its zone, and a zone is often out of GPUs: on 2 January 2027 `europe-west4-b` was, and `-c` was not. `europe-west4-a` has no L4 at all
([list of zones](https://docs.cloud.google.com/compute/docs/regions-zones/gpu-regions-zones)). This starts a small test machine, which deletes itself after 10 minutes. If Google answers `ZONE_RESOURCE_POOL_EXHAUSTED`, try the next zone:

```sh
gcloud compute instances create l4-test --zone=europe-west4-c --machine-type=g2-standard-8 --maintenance-policy=TERMINATE \
    --max-run-duration=10m --instance-termination-action=DELETE
gcloud compute instances delete l4-test --zone=europe-west4-c    # The GPU limit is 1, so remove it before the next step
```

```sh
# 1. Copy the disk. The machine is off for a few minutes, so that the copy is clean.
scripts/gcp_gaia_run.sh stop
gcloud compute snapshots create gaia-copy --source-disk=gaia-dr4-runner-data --source-disk-zone=europe-north1-a
scripts/gcp_gaia_run.sh start

# 2a. GPU
gcloud compute disks create gaia-gpu-data --source-snapshot=gaia-copy --zone=europe-west4-c --type=pd-balanced
scripts/gcp_gaia_run.sh create --mode full --progress --name gaia-gpu --zone europe-west4-c \
    --machine g2-standard-8 --threads 8 --on-demand --disk-type pd-balanced --max-hours 72

# 2b. Or newer processors
gcloud compute disks create gaia-c4-data --source-snapshot=gaia-copy --zone=europe-north1-a --type=hyperdisk-balanced
scripts/gcp_gaia_run.sh create --mode full --progress --name gaia-c4 --zone europe-north1-a \
    --machine c4-highcpu-32 --threads 32 --disk-type hyperdisk-balanced --max-hours 168
```

* **After an hour**, compare "seconds per file" on the new machine's page with the old one. If it is faster and looks normal, `stop` the old machine. Until then both search, and both cost money.
* All later commands for the new machine need its `--name` and `--zone`, such as `status --name gaia-gpu --zone europe-west4-c`.
* **On a GPU machine**, setup may restart the machine once, to load the kernel that the driver is made for. `survey` runs with `--gpu on`, so without a working GPU it stops instead of searching slowly.
  Results match those of processors: in two real files, 6 of 198,753 stars got another period, none of them significant.
* **`--on-demand`** costs more than Spot, but Google does not take the machine back for others. The hard stop time and the power-off at the end work the same way. It also works with other machines.
* **Afterwards**, follow [When the run ends on a GPU machine](#when-the-run-ends-on-a-gpu-machine).

### When the run ends on a GPU machine

The machine finishes by itself: it runs `bright_stars.py` over all sections, packs the export, and switches off. The results are then only on its 800 GB disk, which costs about $3 a day. Do not start the GPU machine
again for the rest, because its GPU may be taken. Put the disk into an ordinary machine, which finds nothing left to search, packs again, copies everything to a bucket in the same region and switches off:

```sh
# 1. A private bucket for the results, about $12 a month for 600 GB
B=gs://YOUR-BUCKET-NAME
gcloud storage buckets create $B --location=europe-west4 --uniform-bucket-level-access --public-access-prevention --soft-delete-duration=0
SA=serviceAccount:$(gcloud projects describe $(gcloud config get-value project) --format="value(projectNumber)")-compute@developer.gserviceaccount.com
gcloud storage buckets add-iam-policy-binding $B --member=$SA --role=roles/storage.objectUser
gcloud storage buckets add-iam-policy-binding $B --member=$SA --role=roles/storage.legacyBucketReader

# 2. The disk moves to a machine without a GPU (~$0.30/h, a few hours)
scripts/gcp_gaia_run.sh delete --name gaia-gpu --zone europe-west4-c        # Keeps the disk
scripts/gcp_gaia_run.sh create --mode full --progress --name gaia-gpu --zone europe-west4-c --machine e2-standard-8 --threads 8 \
    --on-demand --disk-type pd-balanced --gcs-bucket $B/gaia-dr4 --sync-hours 0 --max-hours 72

# 3. When the page says "Finished": look at the sizes, then copy home only the small files
gcloud storage ls -l "$B/gaia-dr4/*.tar" "$B/gaia-dr4/*.csv"
gcloud storage cp "$B/gaia-dr4/run-*.tar" $B/gaia-dr4/bright-stars.csv data/

# 4. Delete the disk. This refuses unless the machine recorded a complete upload
scripts/gcp_gaia_run.sh start --name gaia-gpu --zone europe-west4-c          # More than 72 hours later, add --extend-hours 4
scripts/gcp_gaia_run.sh status --name gaia-gpu --zone europe-west4-c         # Look for UPLOAD_STATUS=ok and all files done
scripts/gcp_gaia_run.sh delete --delete-disk --name gaia-gpu --zone europe-west4-c

# 5. Only now the old machine, its disk and the snapshot. --force, because nothing was exported from that disk
scripts/gcp_gaia_run.sh delete --delete-disk --force
gcloud compute snapshots delete gaia-copy
```

If the page says "Finished, but some files failed", step 2 tries those files again. `bright_stars.py` needs every file, so do not go on to step 4 while any is missing.

## Progress page

Add `--progress` to `create` (supported for `--mode test` and `--mode full`, not `--mode changes`), and the machine keeps a private web page up to date: files done, time left, events, self-check, disk space, pace, and
what to do when something is wrong. `create` prints its address, and `scripts/gcp_gaia_run.sh progress` prints it again, says whether the
machine runs, and saves a copy of the page in `data/`, in case the address does not open.

* **It works while the machine is off.** The page is one file in a Cloud Storage bucket. The machine replaces it every 5 minutes, and once more when Google
  takes the machine back. If no report comes for 20 minutes, the page says so by itself and shows the command that starts the machine again. The page cannot start the machine or send a message;
  [automatic restart](#automatic-restart) can start it.
* **Bookmark the address that `create` printed.** After sign-in, Google swaps it for a temporary one, and reloading that later gives an error such as "Locked Domain Expired". Open the original address again.
* **Only you can open it**, on any device where you are signed in to Google with the account that ran `create`. The bucket is set so that it cannot be made public. Its name holds a
  hash instead of the project's name, and no port is opened on the machine.
* **After a failure, it shows the end of the log**, so the reason can be read while the machine is off.
* **It costs almost nothing:** about 300 small uploads a day, a few cents for the whole run. Each report takes under a second of one thread, at the lowest priority, and about 90 MB of memory for a
  moment (measured with 33,500 finished files). If a report fails, the search goes on.
* It is set up only by `create`, so a machine that already runs cannot get one. It does not change the results or the settings, and also works on a data disk with an older copy of the repository.
* If you sign in with several Google accounts, the browser may pick another one and refuse. Switch to the right one, or use the copy.
* `delete` keeps the page. Remove it with `gcloud storage rm -r gs://gaia-progress-...`, with the name from the address.

To see the page of any run folder: `python3 scripts/gcp_progress.py --mount FOLDER --out page.html`, where `FOLDER/run` is the run folder.

## Automatic restart

Google can take a Spot machine back at any time, and then leaves it stopped. This starts it again, also while your own computer is off, and for a machine that already runs:

```sh
scripts/gcp_gaia_run.sh auto-restart on       # Add --name and --zone if you changed them
scripts/gcp_gaia_run.sh auto-restart status   # On or off, the last looks, and what it would do now
scripts/gcp_gaia_run.sh auto-restart off
```

Every 5 minutes, a small workflow in your Google Cloud project ([gcp_auto_restart.yaml](../scripts/gcp_auto_restart.yaml)) looks at the machine. If Google has no room at that moment, the next look tries again.

| The machine is off because | What happens |
| --- | --- |
| Google took it back, or its hardware failed | It is started, and the search goes on after the last finished file |
| The run ended, or failed for good, and switched it off | It stays off |
| You stopped it, with `stop` or on Google's website | It stays off until you start it |
| Its hard stop time has come, or comes within 10 minutes | It stays off |
| It has no hard stop time (`--max-hours 0`) | It stays off |

* **It cannot move the hard stop time.** It reads the time from the machine, and works from an account that can only look at machines and start them.
* **How it tells the cases apart:** by the machine's last stop in Google Cloud's own list of operations. It does not see the halt marker on the disk. So if Google takes back a finished machine that you
  started again to copy results, it comes back on. Turn automatic restart off, or `stop` the machine, when you are done.
* **If Google has no room for very long**, it can give up. Google promises to keep the list of operations for only an hour, though usually keeps it for days. Once the stop has left that list, start the machine yourself.
* **It stays on for a new machine with the same name**, so `delete` and `create` need nothing extra. `delete --delete-disk` turns it off.
* **Cost:** a few cents for a whole run. The schedule is free if you have at most three, and the workflow takes about 35,000 steps a month at $0.01 per 1,000.
* `off` removes the schedule. The workflow and its account `gaia-auto-restart` stay, do nothing and cost nothing.

## Operational watch-list during a multi-day Spot run

Six operational details worth monitoring while a multi-day Gaia DR4 Spot VM runs (from the [1 Jan 2027 audit](audit.md#full-project-audit-1-january-2027-commit-54c0be7)):

1. **Boot-time 4 s ESA speed probe + non-resetting `/mnt/gaia/.runner-failures` (`HIGH`):** While running, `survey` backs off indefinitely on ESA outages without counting failures. On reboot after a preemption, however, `survey full` first runs `machine::download_speed` (`crates/survey/src/machine.rs:54-78`); if ESA is unreachable at boot, `survey` exits `1`, `systemd` retries 5× in ~2.5 min (`RestartSec=30`), and `/mnt/gaia/.runner-failures` is **never reset on healthy preempted stretches** (only on terminal exits `0|3|4|5`). Five cumulative boot-time failures write `.runner-halt` (`STATE=failed_max_retries`) and call `systemctl poweroff` (`guestTerminate`), which permanently stops `gcp_auto_restart.yaml` from restarting the VM. *Recovery:* if the progress page reports `"Stopped after repeated crashes"`, the machine is off, so run `scripts/gcp_gaia_run.sh start` first. It comes back idle. Then read `scripts/gcp_gaia_run.sh logs`, and continue with `scripts/gcp_gaia_run.sh resume`, which also clears the counter.
2. **Default `--threads` leaves 1/6 of vCPUs idle (`14` of `16` on `e2-highcpu-16`):** Leaving `--threads` unset calls `Machine::use_threads()`, which reserves `threads / 6` for desktop use. Pass `--threads 16` (or `8` on Free Trial `e2-highcpu-8`) at `create` on dedicated VMs to save up to 12.5% wall time. *The run that started on 31 December already uses 16.*
3. **Fixed `--termination-time` (default `192h`; the run that started on 31 December has `432h`, to 18 January 05:29 UTC) counts stopped/preempted wall time:** Watch the progress page's deadline warning; if Spot preemptions push completion past `--termination-time`, `stop` the machine, or wait until the limit has stopped it, then run `scripts/gcp_gaia_run.sh start --extend-hours <H>`.
4. **Prolonged Spot capacity stockouts aging out of `zoneOperations`:** GCP guarantees operation retention for ≥1 hour (usually days). If the progress page shows `"No report from the machine"` for >30–60 min despite `auto-restart on`, run `scripts/gcp_gaia_run.sh auto-restart status` and manually `start` once capacity returns (or snapshot/clone the disk to another zone).
5. **`800 GiB` disk margin near 95–100%:** The `~630 GB` store estimate combines an early scaling with a `+210 GB` PR #53 delta measured on 30 sections without period search, `survey` halts cleanly at `20 GB` free (`STATE=stopped_early`), and `share_gaia.sh` writes `run-100pct.tar` onto the same `/mnt/gaia` filesystem. `pd-standard` can be resized online (`gcloud compute disks resize <disk> --size 1000GB --zone <zone>` + `sudo resize2fs /dev/disk/by-id/google-gaia-data`), followed by `scripts/gcp_gaia_run.sh resume`.
6. **3-hour `gcloud storage rsync -r` over ~201,000 files on `pd-standard` & post-run `auto-restart`:** When `--gcs-bucket` is enabled on a low-IOPS `pd-standard` disk, consider `--sync-hours 12` (or `0`, syncing only on exit) if periodic sync crawls compete with `survey`. Always run `scripts/gcp_gaia_run.sh auto-restart off` before booting a finished VM to export results, so a preemption during export cannot leave the VM booted idle on `.runner-halt`.

## Step-by-step workflow

### 1. Dry-run and 1% test (`~1-2 hours`, `< $1`)

Always validate throughput, disk I/O, and credit burn on 1% of the sky (~47 GB download, ~7 GB output) first:

```sh
# Preview exact gcloud commands and --termination-time without creating anything
scripts/gcp_gaia_run.sh create --mode test --disk-gb 60 --dry-run

# Launch 1% test on an 800 GB disk you will reuse for the full run
scripts/gcp_gaia_run.sh create --mode test --zone europe-north1-a --machine e2-highcpu-16 --disk-gb 800
```

On the Free Trial:

```sh
scripts/gcp_gaia_run.sh create --mode test --zone europe-north1-a --machine e2-highcpu-8 --threads 8 --max-hours 8 --disk-gb 800
```

Monitor progress at any time (shows VM state, `--termination-time`, active git commit, upload/export state, disk space, and `./survey status`):

```sh
scripts/gcp_gaia_run.sh status
scripts/gcp_gaia_run.sh logs
```

* `--ref` accepts a branch, tag, or commit SHA. When creating a new VM against an existing data disk that already has `/mnt/gaia/run/run.toml`, the startup script keeps the checked-out commit (so finished sections are never invalidated) and warns if `--ref` points elsewhere; pass `--update-repo` only if you intentionally want to switch commits.

### 2. Run the full Gaia DR4 sky (keeps what the 1% test finished)

Once the 1% test finishes cleanly and powers off, delete the VM (keeping the 800 GB disk) and recreate it in `--mode full` (optionally with a same-region GCS backup bucket):

```sh
scripts/gcp_gaia_run.sh delete
scripts/gcp_gaia_run.sh create --mode full \
    --zone europe-north1-a \
    --machine e2-highcpu-16 \
    --disk-gb 800 \
    --gcs-bucket gs://YOUR-EUROPE-NORTH1-BUCKET/gaia-dr4
```

* **If Spot preempts the VM:** GCP stops the instance (`--instance-termination-action=STOP`) and leaves the 800 GB data disk intact. A standalone Spot VM does **not** restart itself after preemption. Turn on [automatic restart](#automatic-restart), or run `scripts/gcp_gaia_run.sh start` to boot it back up, after which `gaia-survey.service` automatically resumes on boot from the last completed section.
* **Parallelizing across multiple Spot VMs:** Pass `--name gaia-1 --share 1/2` and `--name gaia-2 --share 2/2` to cut wall time in half (about 3 days on two `e2-highcpu-16` VMs for the same total compute cost). See the bright-star note below for combining multi-VM shares.
* **Soft time caps:** Passing `--hours H` tells `survey` to stop cleanly after `H` hours (exit `3`), sync to GCS, write `.runner-halt`, and power off.

On the Free Trial, with a [progress page](#progress-page):

```sh
scripts/gcp_gaia_run.sh delete
scripts/gcp_gaia_run.sh create --mode full --progress --zone europe-north1-a --machine e2-highcpu-8 --threads 8 --max-hours 360 --disk-gb 800
```

### 3. Bright-star cross-section check (`python/bright_stars.py`)

First-boot setup pre-installs `numpy` and `pyarrow` into `/mnt/gaia/astro-research/.venv`.

* **Single-VM full run (no `--share`):** When `survey` finishes with exit code `0`, `gaia-survey-runner.sh` automatically runs `python python/bright_stars.py /mnt/gaia/run -o /mnt/gaia/run/bright-stars.csv` over all sections together, before running `scripts/share_gaia.sh`, uploading to GCS, and powering off. Both `export` and `upload-gcs` include `bright-stars.csv` alongside `run-*.tar`.
* **Multi-VM `--share` runs:** `bright_stars.py` needs the `bright` tables of **every** section together, so the runner skips it on partial shares. After all share VMs finish, merge their run folders with `./survey combine`, then run `python python/bright_stars.py <combined_dir> -o bright-stars.csv`.

### 4. Optional `changes` run (~5-6 hours, `< $1`)

After `survey full` completes (never simultaneously, since both saturate the ESA connection), you can run the 1.5 TB [changes](changes.md) search on the same persistent disk (`--progress` is not supported for `--mode changes`):

```sh
scripts/gcp_gaia_run.sh delete
scripts/gcp_gaia_run.sh create --mode changes --zone europe-north1-a --machine e2-highcpu-16 --disk-gb 800
```

When it finishes, start the VM and pass `--mode changes` to `export` (omitting `--mode changes` defaults to `test` and exports the `survey` tar instead of `changes/*.csv`):

```sh
scripts/gcp_gaia_run.sh start
scripts/gcp_gaia_run.sh export --mode changes --out data
```

### 5. Fetch results after completion and tear down

When a run finishes, the VM powers itself off with `/mnt/gaia/.runner-halt` set. Boot it back up to pull your export (add `--extend-hours 4` if `--termination-time` has passed); because `.runner-halt` is present, the VM stays up quietly instead of restarting the runner or powering off:

```sh
scripts/gcp_gaia_run.sh start
scripts/gcp_gaia_run.sh status
scripts/gcp_gaia_run.sh export --out data            # or add --mode changes for a changes run
```

For `survey` runs, `export` copies the compact `run-*.tar` archive and `bright-stars.csv` into `data/` (well inside the 200 GiB/mo free Standard Tier egress allowance) and records a verified export receipt.

If you also want to archive the full ~630 GB store in a **same-region** Cloud Storage bucket (`$0.00` transfer, `~$13/mo` Standard or `~$6.30/mo` Nearline) before deleting the VM and disk:

```sh
scripts/gcp_gaia_run.sh upload-gcs gs://YOUR-EUROPE-NORTH1-BUCKET/gaia-dr4
scripts/gcp_gaia_run.sh delete --delete-disk
```

(`delete --delete-disk` refuses to remove the disk unless `export` or `upload-gcs` has succeeded, unless you explicitly pass `--force`.)
