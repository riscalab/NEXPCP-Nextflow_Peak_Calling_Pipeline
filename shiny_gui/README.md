# NEXPCP Shiny run builder (prototype)

This folder contains a browser-based form for the peak-calling Nextflow pipeline. It builds an `SBATCH` script, shows the script for review, can submit it with `sbatch`, polls SLURM status, shows the latest Nextflow process progress table, tails the run logs, and displays published PNG/PDF plots as files settle in the run directory. The plot dashboard separates plots into tabs by their published directory and loads only plots for the selected directory.

The app does not open a native desktop window on the cluster. It runs on an HPC host and the user opens its page in a browser. On clusters without a supported web portal, use an SSH tunnel from your laptop.

## Requirements

On the HPC host, the app needs R with the `shiny`, `processx`, `jsonlite`, `httr2`, and `pdftools` packages. The environment used by the generated job must provide Nextflow, the configured Conda environment, and the tools/containers required by the pipeline. To submit jobs, `sbatch`, `squeue`, and `sacct` should be available in the Shiny server's environment.

Install the R packages once if they are not already available:

```r
install.packages(c("shiny", "processx", "jsonlite", "httr2", "pdftools"))
```

## AI plot captions

The **Plot dashboard** has an opt-in **Generate AI captions for plots** checkbox. You can enable it before or after generating a script, submitting a run, or resuming a run. Captions are generated only for plots under `heatmaps/` and `nextflow_R_script_outputs/`; other plots remain visible in the dashboard but are not sent for captioning. Captions are generated as eligible plots appear and saved under `.shiny_plot_captions/` in the run folder; resume runs reuse saved captions. The app waits until a published plot stops changing before displaying it or sending it for captioning. A background worker matches plot filenames to Nextflow work-directory shards instead of recursively scanning every task file. It sends the matching task's `.command.sh`, task input filenames, recent matching Nextflow log lines, adjacent published outputs, and run parameters once for a group of up to eight plots from that same task. One model request returns a separate caption for each plot in the group. The app briefly coalesces plots that are published a moment apart, prioritizes newer plots, and runs up to four batch requests concurrently. A plot card appears as soon as the app detects a PNG or PDF; while the file is still being written/copied, the card says so and does not claim the plot is ready.

Captioning uses the OpenAI Responses API and requires outbound HTTPS access from the RStudio/login host. The app sends the plot image (PDFs are rendered as a PNG preview) plus the run/task context to the API. Do not enable this for data your lab is not allowed to send to the configured API. API usage may incur cost. The API key is read only from the Shiny R process environment; it is not written into the SBATCH script or caption cache. Set `NEXPCP_OPENAI_API_KEY` before starting the app, for example in the RStudio session:

Keep the key in a lab-approved secret manager or a private file outside the pipeline checkout (with owner-only permissions), then load it into the RStudio session without putting the key itself in the project or SBATCH script:

```r
key_file <- path.expand("~/.nexpcp_openai_key")
Sys.setenv(NEXPCP_OPENAI_API_KEY = trimws(readLines(key_file, n = 1L, warn = FALSE)))
Sys.setenv(NEXPCP_CAPTION_MODEL = "gpt-6-astra") # optional; this is the default
```

Restart the app after setting the key. Use **Retry failed captions** after fixing a missing key, network, package, or API error.

If the API rejects a caption request, the plot card and its `.shiny_plot_captions/*.error` file show the HTTP status, selected model, API explanation, and any returned error code, parameter, and request ID. The worker log also records that diagnostic; it does not log the request body or API key. A generic HTTP 400 alone is not enough to identify the cause. If you update only `caption_worker.R` in the checkout used by the app, newly launched caption workers use it immediately: click **Retry failed captions** after existing workers finish. There is no need to rerun the pipeline. Base64 image data is sent without embedded line breaks.

## Start through Open OnDemand RStudio (recommended when available)

1. Sign in to your cluster's Open OnDemand portal and start its **RStudio** interactive app. Request an interactive session long enough for the period you want to monitor the run.
2. In RStudio, open the pipeline checkout and then open `shiny_gui/app.R`. Use RStudio's **Run App** button. The Shiny interface should open in RStudio's Viewer pane (or in a browser tab routed through the OOD session). No separate SSH port-forward is needed.
3. In the app's **Job** tab, check that `sbatch`, `squeue`, and `sacct` are found in the R session's PATH. The app calls those commands from the RStudio session. If they are missing, load the cluster's SLURM/software modules before starting the app, or ask the HPC team how to expose them in the OOD RStudio environment.
4. Generate and inspect the SBATCH script, then submit it from the app. The Job tab refreshes SLURM state and the latest Nextflow progress table every five seconds. Keep the RStudio session open to view live status and plots; an already-submitted pipeline job continues if the RStudio session ends, but live monitoring stops.

Open OnDemand serves RStudio through your browser; it does not create a native desktop window. Whether SLURM jobs may be submitted from an RStudio interactive compute session depends on cluster policy. Confirm this with your HPC administrators if `sbatch` is unavailable or submission is restricted.

## Start on an HPC login node with an SSH tunnel

Use this only if cluster policy allows long-running services on login nodes. Start the app on loopback:

```bash
cd /path/to/current_pcp_with_new_wu_lei_analysis_update
R -e "shiny::runApp('shiny_gui', host='127.0.0.1', port=7788, launch.browser=FALSE)"

# use this for getting the api key and starting the shiny app also.
R -e 'key_file <- path.expand("~/.nexpcp_openai_key"); Sys.setenv(NEXPCP_OPENAI_API_KEY = trimws(readLines(key_file, n = 1L, warn = FALSE))); Sys.setenv(NEXPCP_CAPTION_MODEL = "gpt-6-astra"); shiny::runApp("shiny_gui", host = "127.0.0.1", port = 7788, launch.browser = FALSE)'
```

From a laptop terminal, forward the port (replace the username and host):

```bash
ssh -N -L 7788:127.0.0.1:7788 your_user@login.cluster.edu
```

Open `http://127.0.0.1:7788` in a browser. Keep both the Shiny process and tunnel running. If you use a jump host, add your usual SSH `-J` option.

## Using the GUI

When the app opens, choose **Start a new pipeline run** or **Resume from a generated script** in the left panel.

The main navigation includes **Pipeline README** and **Shiny app README** tabs for opening both user guides inside the app. The pipeline README follows the pipeline file selected in **Run setup** when that checkout contains a README.

### Start a new run

1. In **Run setup**, set the pipeline path, lab shell setup file, Conda environment, output parent directory, SLURM resources/account, and run label. The current defaults reflect this lab's configuration and may need to be changed on a different cluster.
2. In **BAMs and calling**, enter the experimental and comparison BAM/BAI glob patterns, read layout, caller, treatment label, thresholds, peak size, and BigWig normalization. For SICER2, enter both IgG patterns and its parameters.
   If the BAM names do not put `condition_assay_replicate_bioreplicate` in the first four underscore-separated fields, select **Yes, stage my peak-calling BAMs with PCP field names**. Enter one mapping row per BAM in the form `BAM path | condition | assay/mark | replicate | biological replicate | optional BAI path`. The app stages the renamed links under `renamed_bams/` (copying a file if creating a link fails), points the run at that folder, and leaves source files untouched. Labels must not contain underscores. It reuses the original BAI index under the matching renamed filename; if no readable BAI exists, index the BAM before starting.
3. In **Additional files**, enter alternate reference, annotation, gene-set, ATAC, RNA/Pro-seq, histone, or Roadmap paths as needed. A blank field omits that override and leaves the pipeline's existing default in place. Those defaults include lab-specific file locations, so check them before running a different dataset.
4. In **Analysis and plots**, select optional analyses. The app scans the run directory for published files and displays original PNG/PDF plots in **Plot dashboard**, grouped into subtabs by the directory that published each plot. Only plots in the selected subtab are loaded; selecting another subtab refreshes the plot scan and loads that directory's latest stable files. Updated plots use a new file version URL so the browser does not keep showing a cached older image. PDF text resizing is disabled; old files inside `scaled_plot_pdfs/` or `scaled_pdfs/` are excluded from the dashboard. The **Run outputs** tab lists every stable file it finds, while skipping Nextflow's internal `work` and `.nextflow` directories.
5. Choose **Generate SBATCH script**. Open the **Generated script** tab and inspect the script and run paths.
6. Click **Run generated script with SLURM** below the script to submit it. The app calls `sbatch` from the Shiny process, so it must be running on a host with access to the same filesystem, SLURM commands, Nextflow setup, and pipeline inputs. The button appears after script generation and hides after SLURM accepts the job, to prevent duplicate submission. This button works whether the Nextflow task executor is `slurm` or `local`; both modes run inside the submitted SBATCH job.

The additional experimental BAM glob starts with a pattern that matches no files. Leave it in place when your run has no additional group, or replace it with the BAM/BAI glob when it does. Do not leave this field blank.

### Resume an existing run

There is one resume path: select **Resume from a generated script**, enter the full path to the original `submit_pipeline.sh`, and click **Load script and prepare resume**. The original run folder must still contain its `.nextflow/` cache and `work/` files. Before loading, you may enter optional overrides for the SLURM account, SBATCH driver partition, and Nextflow task partition. Blank fields preserve the values from the original script. The app reads the SBATCH settings and Nextflow command, creates `submit_pipeline_resume.sh` in that run folder, and adds `-resume` if it is not already present. It preserves an existing `-resume <session-id>` when the script has one.

To add RNA-seq or Pro-seq BAMs to that resumed run, enter additional control and/or treatment BAM/BAI glob patterns in the resume fields before loading the script. Enter one glob per line. The app writes the added patterns as separate resume parameters, separated by semicolons, and the pipeline combines them with the original patterns (including pipeline defaults if the original script omitted an override). The pipeline processes them together, so new BAMs can generate new BigWigs and plots while completed tasks for existing inputs remain eligible for Nextflow resume caching. Leave the extra fields blank to resume with the original RNA/Pro-seq inputs only.

To add peak-calling BAMs whose filenames need reordering, select **Yes, stage my peak-calling BAMs with PCP field names** and enter mapping rows in the same format as for a new run. The generated resume script stages those files in the existing run directory's `renamed_bams/` folder and adds those patterns to the existing experimental/comparison BAM inputs. It does not alter the original BAMs or replace their indexes.

After loading, open **Generated script** and check the prepared command. Click the same **Run generated script with SLURM** button used for a new run. The app submits from the original run directory, follows the SLURM output/error paths from the loaded script, and refreshes the **Job**, **Pipeline log**, **Run outputs**, and **Plot dashboard** tabs for that resumed run. The original script is left unchanged. Use the same pipeline revision, inputs, and parameters when you want Nextflow to reuse completed tasks.

### Running another test without restarting the app

Keep the same RStudio/OnDemand session and app browser tab open. To start another test, use **Start a new pipeline run**, edit the inputs, then click **Generate SBATCH script** and **Run generated script with SLURM**. The app creates a separate timestamped run folder and begins showing that run's logs and outputs. You do not need to restart Shiny or create a new tunnel while the existing RStudio/OnDemand session and its browser connection remain active. If the OOD/RStudio session or a manually created SSH port-forward has ended, reconnect that session/tunnel first; the app cannot revive a stopped connection.

## Prototype limitations

- The interface is a first prototype. It does not replace checking the pipeline's current defaults, the lab README, or cluster-specific instructions.
- File values are passed as Nextflow parameters; glob syntax should be entered exactly as expected by Nextflow, for example `bam_files/sample_*{bam,bam.bai}`.
- The browser only shows PNG and PDF files published below the selected run directory. Files published elsewhere will not appear in the dashboard. PDF resizing is disabled; the dashboard shows the original plots.
- The R session must remain available for live status and plot updates. If the browser disconnects, an already-submitted SLURM job continues independently.
- This prototype does not validate that all supplied input files exist or that each glob matches the intended samples. Review the generated command and pipeline log.
