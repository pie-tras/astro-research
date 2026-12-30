# Running the Full Gaia DR4 Survey on Google Cloud (AI Ultra Credits)

Searching all of Gaia DR4 downloads **3.9 TB** from ESA and writes **~420 GB** of processed results ([run-manager.md](run-manager.md)). On a Google Cloud Compute Engine Spot VM, internet **ingress is free (\$0.00, unlimited)**, and the full run fits inside a single month of **Google AI Ultra** Google Cloud developer credits (**\$40/month** on AI Ultra 5x, **\$100/month** on AI Ultra 20x) — provided you avoid internet egress on the raw 420 GB store.

## Cost and network budget

All rates are indicative December 2026 GCP Spot/Standard rates; verify current regional SKU rates in the Cloud Console before launching a multi-day run.

| Component | Configuration | Typical cost | Notes |
| --- | --- | ---: | --- |
| ESA → GCP download (3.9 TB) | Internet ingress | **\$0.00** | Unlimited free ingress on GCP; `europe-north1` / `europe-west1` sit close to ESA |
| Compute (`./survey full`, ~2,304 vCPU-hr) | `e2-highcpu-16` Spot (`europe-north1-a`, ~6 days) | **~\$20–\$25** | `~\$0.14/hr` Spot; `europe-west1` is `~\$0.23/hr` (`~\$34` total) |
| Faster CPU alternative | `c3-highcpu-22` Spot (`us-central1-a`, ~3–4 days) | **~\$25–\$33** | Faster AVX-512 SIMD per core (`~\$0.33/hr` Spot, 44 GB RAM) |
| Persistent data disk (1 week) | 500 GB `pd-standard` (`\$0.04/GB-mo`) | **~\$5** | Use `--no-auto-delete` so Spot preemptions never lose completed sections |
| Optional `changes` pass (1.5 TB) | Same VM after `survey full` (~5–6 h, 0.4 GB output) | **< \$1** | Searches changing eclipses, vanished stars, and lasting steps ([changes.md](changes.md)) |
| Downloading results home | `scripts/share_gaia.sh` compact `.tar` (~0.35–12.5 GB) | **\$0.00** | **Standard Tier** networking includes **200 GiB/mo free** internet egress |
| Optional full-store archive | Same-region Cloud Storage Standard (`420 GB`) | **\$8.40/mo** | In-region VM → GCS copy is \$0.00 (`Nearline` is `\$4.20/mo`) |
| **Total for 100% of Gaia DR4** | **1-week Spot run + compact export** | **~\$25–\$40** | Fits inside 1 month of AI Ultra 5x (\$40) or 20x (\$100) credits |

## Before you launch

1. **Claim your Google AI Ultra GCP credits:** Sign in to Google AI Studio (or Google Developer Program *My Benefits*) with your AI Ultra account, link your Cloud Billing account, and check **"Auto-apply future Google Developer Program credits"**. Each monthly grant lasts 12 months.
2. **Prepay cash floor gotcha:** If your Cloud Billing account uses Google's Prepay plan, keep a small paid deposit (typically **\$5**) above \$0. Google spends promotional credits first, but pauses resources if the prepaid cash balance reaches \$0.
3. **Set a billing budget alert** (e.g., at \$25 / \$40 / \$80) in Cloud Billing before starting.
4. **Never download the raw 420 GB `store/` over internet egress** (~35–50 USD beyond the free tier). Always run [scripts/share_gaia.sh](../scripts/share_gaia.sh), [quiet_dips.py](../python/quiet_dips.py), or `changes` **on the VM**, and copy home only the compact exported `.tar`.

## Step-by-step workflow

[scripts/gcp_gaia_run.sh](../scripts/gcp_gaia_run.sh) wraps the `gcloud` commands with Standard Tier networking, a persistent data disk (`auto-delete=no`), a `systemd` unit (`gaia-survey.service`) that auto-resumes on every reboot after Spot preemption, and automatic VM power-off on clean exit (`exit 0`).

### 1. Dry-run and 1% test (`~1–2 hours`, `< \$1`)

Always validate throughput, disk I/O, and credit burn on 1% of the sky first:

```sh
# Preview exact gcloud commands without creating anything
scripts/gcp_gaia_run.sh create --mode test --disk-gb 60 --dry-run

# Launch 1% test on a Spot VM near ESA
scripts/gcp_gaia_run.sh create --mode test --zone europe-north1-a --machine e2-highcpu-16 --disk-gb 500
```

Monitor progress at any time:

```sh
scripts/gcp_gaia_run.sh status
scripts/gcp_gaia_run.sh logs
```

### 2. Run the full Gaia DR4 sky (keeps what the 1% test finished)

Once the 1% test finishes cleanly, switch the same VM/disk (or recreate the VM reusing the existing 500 GB disk) to `--mode full`:

```sh
scripts/gcp_gaia_run.sh delete
scripts/gcp_gaia_run.sh create --mode full --zone europe-north1-a --machine e2-highcpu-16 --disk-gb 500
```

* **If Spot preempts the VM:** GCP stops the instance (`--instance-termination-action=STOP`) and leaves the 500 GB data disk intact. Restart it with `scripts/gcp_gaia_run.sh start` (or run a 1-node Managed Instance Group if you want automatic restart on preemption); `gaia-survey.service` immediately resumes from the last completed section.
* **Parallelizing across multiple Spot VMs:** Pass `--name gaia-1 --share 1/2` and `--name gaia-2 --share 2/2` to cut wall time in half (about 3 days on two `e2-highcpu-16` VMs for the same total compute cost), then combine exports or GCS stores afterward.
* **Optional same-region GCS backup:** Pass `--gcs-bucket gs://YOUR-EUROPE-NORTH1-BUCKET/gaia-dr4` so the VM syncs `/mnt/gaia/run` and the compact `.tar` to Cloud Storage automatically right before powering itself off.

### 3. Optional `changes` run (~5–6 hours, < \$1)

After `survey full` completes (never simultaneously, since both saturate the ESA connection), you can run the 1.5 TB [changes](changes.md) search on the same VM:

```sh
scripts/gcp_gaia_run.sh delete
scripts/gcp_gaia_run.sh create --mode changes --zone europe-north1-a --machine e2-highcpu-16 --disk-gb 500
```

### 4. Export compact results and tear down

Pull only the compact exported archive (well inside the 200 GiB/mo free Standard Tier egress allowance):

```sh
scripts/gcp_gaia_run.sh export --out data
```

If you want to keep the full 420 GB store for later on-cloud queries without paying for a Persistent Disk, copy it to a **same-region** Cloud Storage bucket (`\$0.00` transfer) and delete both the VM and disk:

```sh
scripts/gcp_gaia_run.sh upload-gcs gs://YOUR-EUROPE-NORTH1-BUCKET/gaia-dr4
scripts/gcp_gaia_run.sh delete --delete-disk
```
