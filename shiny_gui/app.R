suppressPackageStartupMessages({
  library(shiny)
  library(processx)
})

first_existing <- function(paths) {
  hits <- paths[file.exists(paths)]
  if (length(hits)) normalizePath(hits[[1]], mustWork = FALSE) else paths[[1]]
}

app_dir <- normalizePath(getwd(), mustWork = FALSE)
pipeline_default <- first_existing(c(
  file.path(app_dir, "call_peaks_analysis_pipeline.nf"),
  file.path(app_dir, "..", "call_peaks_analysis_pipeline.nf")
))
run_root_default <- file.path(dirname(pipeline_default), "shiny_runs")
other_control_bams_default <- "__nexpcp_no_additional_control_bams__/*{bam,bam.bai}"

path_fields <- list(
  "Genome and annotation" = c(
    ref_genome = "Reference FASTA",
    ref_genome_size = "Reference FASTA index (.fai)",
    gtf_file = "Gene annotation GTF",
    knownGene_bed_file = "KnownGene BED",
    enrichTSS_bed_region = "Gene/TSS BED for TSS enrichment"
  ),
  "Differential-expression gene sets" = c(
    wtvs_lowup = "Up-regulated gene-body BED",
    wtvs_lowdown_nochange = "Down/comparison gene-body BED",
    wtvs_lownochanging = "Unchanged gene-body BED",
    proseq_up_genes = "Pro-seq up-regulated gene BED",
    proseq_down_genes = "Pro-seq down-regulated gene BED",
    proseq_unchanging_genes = "Pro-seq unchanged gene BED"
  ),
  "ATAC and methylation" = c(
    control_ATAC_bigwig = "ATAC control BigWig",
    treatment_ATAC_bigwig = "ATAC treatment BigWig",
    control_ATAC_bam = "ATAC control BAM/BAI glob",
    treatment_ATAC_bam = "ATAC treatment BAM/BAI glob",
    up_ATAC_peaks_bed = "ATAC up-regulated peaks BED",
    down_ATAC_peaks_bed = "ATAC down-regulated peaks BED",
    nochange_ATAC_peaks_bed = "ATAC unchanged peaks BED",
    bisulfate_bigwig = "Bisulfite/methylation BigWig",
    cpg_islands_unmasked_bed = "Unmasked CpG-islands BED"
  ),
  "Roadmap, RNA, and histone signal" = c(
    rna_treatment_bam = "RNA/Pro-seq treatment BAM/BAI glob",
    rna_control_bam = "RNA/Pro-seq control BAM/BAI glob",
    histone_broad = "Roadmap broadPeak glob",
    histone_narrow = "Roadmap narrowPeak glob",
    control_histone_signal = "Control histone BAM/BAI glob",
    treatment_histone_signal = "Treatment histone BAM/BAI glob"
  )
)

path_fields_ui <- function(group_name) {
  fields <- path_fields[[group_name]]
  tagList(
    h4(group_name),
    lapply(seq_along(fields), function(i) {
      key <- names(fields)[i]
      textInput(
        key, fields[[i]], value = "",
        placeholder = "Leave blank to use the pipeline's current default"
      )
    })
  )
}


# Nextflow writes its standalone execution report in the launch/run directory.
# Do not search work folders or another run: those can contain unrelated HTML.
latest_nextflow_report <- function(run_dir) {
  if (is.null(run_dir) || !nzchar(run_dir) || !dir.exists(run_dir)) {
    return(list(status = "no_run"))
  }
  files <- list.files(run_dir,
    pattern = "^(NEXPCP_peak_calling_pipeline_run_report_.*|report([._-].*)?)\\.html$",
    full.names = TRUE, ignore.case = TRUE)
  info <- file.info(files)
  keep <- !is.na(info$isdir) & !info$isdir & !is.na(info$mtime)
  files <- files[keep]
  info <- info[keep, , drop = FALSE]
  if (!length(files)) return(list(status = "missing", run_dir = run_dir))
  index <- order(info$mtime, files, decreasing = TRUE)[[1L]]
  file <- files[[index]]
  size <- info$size[[index]]
  complete <- tryCatch({
    con <- file(file, open = "rb")
    on.exit(close(con), add = TRUE)
    seek(con, where = max(0, size - 4096), origin = "start")
    tail <- rawToChar(readBin(con, "raw", n = min(size, 4096)))
    grepl("</html>", tail, ignore.case = TRUE, fixed = FALSE, useBytes = TRUE)
  }, error = function(e) FALSE)
  list(status = if (complete) "ready" else "writing", run_dir = run_dir,
       file = file, name = basename(file), size = size,
       modified = format(info$mtime[[index]], "%Y-%m-%d %H:%M:%S %Z"),
       version = paste(format(as.numeric(info$mtime[[index]]), digits = 17),
                       format(as.numeric(info$ctime[[index]]), digits = 17), size, sep = "-"))
}

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      body { background: #f5f7fa; }
      .well { background: white; border: 1px solid #d9e1ea; }
      .plot-card { background: white; border: 1px solid #d9e1ea;
                   border-radius: 8px; padding: 14px; margin: 10px 0; }
      .plot-card img { max-width: 100%; height: auto; }
      .plot-card iframe { width: 100%; height: 520px; border: 0; }
      .plot-caption { border-top: 1px solid #e5eaf0; margin-top: 12px;
                      padding-top: 10px; line-height: 1.5; white-space: pre-wrap; }
      .subtle { color: #5f6b7a; }
      pre { max-height: 520px; overflow-y: auto; }
    "))
  ),
  titlePanel("NEXPCP peak-calling run builder"),
  p(
    class = "subtle",
    "Build an SBATCH script, review it, then submit from the HPC login environment."
  ),
  p(
    class = "subtle",
    "You can run multiple tests from this same open app: choose a new run, generate a script, and submit it. Keep the RStudio/OnDemand session open to keep this app connected."
  ),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      radioButtons(
        "startup_choice", "What do you want to do?",
        choices = c("Start a new pipeline run" = "new", "Resume from a generated script" = "resume_script"),
        selected = "new"
      ),
      conditionalPanel(
        "input.startup_choice == 'resume_script'",
        textInput("resume_script_path", "Path to the generated SBATCH script", value = "",
                  placeholder = "/path/to/run_directory/submit_pipeline.sh"),
        textInput("resume_slurm_account", "SLURM account override", value = "",
                  placeholder = "Leave blank to keep the account from the script"),
        textInput("resume_driver_partition", "SBATCH driver partition override", value = "",
                  placeholder = "Leave blank to keep the driver partition from the script"),
        textInput("resume_task_partition", "Nextflow task partition override", value = "",
                  placeholder = "Leave blank to keep the task partition from the script"),
        textAreaInput(
          "resume_extra_rna_control_bams",
          "Additional RNA/Pro-seq control BAM/BAI glob pattern(s)",
          value = "", rows = 3,
          placeholder = "One glob per line; leave blank to keep the script's existing control BAMs"
        ),
        textAreaInput(
          "resume_extra_rna_treatment_bams",
          "Additional RNA/Pro-seq treatment BAM/BAI glob pattern(s)",
          value = "", rows = 3,
          placeholder = "One glob per line; leave blank to keep the script's existing treatment BAMs"
        ),
        helpText("New patterns are added to the BAM patterns already in the script. Use the same paired BAM/BAI glob format as the original run."),
        checkboxInput("resume_normalize_bams", "Yes, stage my peak-calling BAMs with PCP field names", value = FALSE),
        conditionalPanel(
          "input.resume_normalize_bams == true",
          p(class = "subtle", "Enter one BAM per line as: BAM path | condition | assay/mark | replicate | biological replicate | optional BAI path. The app will show the normalized names in the generated script and stage them under renamed_bams/ without changing the source files."),
          textAreaInput("resume_experimental_bam_manifest", "Experimental/treatment BAMs (pipeline control_bams group)", value = "", rows = 5,
                        placeholder = "/path/sample.bam | H1low | H3K27me3 | r1 | B1"),
          textAreaInput("resume_comparison_bam_manifest", "WT/control comparison BAMs (pipeline wt_bams group)", value = "", rows = 5,
                        placeholder = "/path/sample.bam | Scrm | H3K27me3 | r1 | B1"),
          helpText("The first four output fields cannot contain underscores because the pipeline splits filenames on underscores. An existing .bam.bai or .bai index is required; its contents remain valid after renaming.")
        ),
        actionButton("resume_from_script", "Load script and prepare resume", class = "btn-success"),
        helpText("The app reads the saved settings and prepares a resume script. Review it in Generated script, then use the same Run button as a new run.")
      ),
      conditionalPanel(
        "input.startup_choice == 'new'",
      tabsetPanel(
        id = "form_tabs",
        tabPanel(
          "Run setup",
          textInput("pipeline_path", "Pipeline file", value = pipeline_default),
          textInput("bashrc_path", "Lab shell setup file", value = Sys.getenv("NEXPCP_BASHRC", "")),
          textInput("conda_env", "Conda environment", value = "nextflow_three"),
          textInput("run_root", "New-run parent directory", value = run_root_default),
          textInput("run_label", "Run label", value = "peak_calling"),
          h4("SBATCH driver resources"),
          textInput("job_name", "SLURM job name", value = "peak_calling"),
          textInput("driver_time", "Driver time", value = "24:00:00"),
          textInput("driver_memory", "Driver memory", value = "20G"),
          numericInput("driver_cpus", "Driver CPUs", value = 1, min = 1, step = 1),
          textInput("driver_partition", "Driver partition", value = "hpc_l40_b"),
          textInput("slurm_account", "SLURM account", value = "risc_hotel_bank"),
          actionButton("generate", "Generate SBATCH script", class = "btn-primary"),
          br(), br(),
          helpText("Generate and review the script first. Then open the Generated script tab and run it from the button below the script.")
        ),
        tabPanel(
          "BAMs and calling",
          h4("BAM groups"),
          textInput("control_bams", "Experimental BAM/BAI glob", value = ""),
          textInput("other_control_bams", "Additional experimental BAM/BAI glob", value = other_control_bams_default),
          helpText("The default pattern matches no files. Replace it with the second BAM/BAI glob if you have an additional group."),
          textInput("wt_bams", "WT/comparison BAM/BAI glob", value = ""),
          checkboxInput("normalize_bams", "Yes, stage my peak-calling BAMs with PCP field names", value = FALSE),
          conditionalPanel(
            "input.normalize_bams == true",
            p(class = "subtle", "Enter one BAM per line as: BAM path | condition | assay/mark | replicate | biological replicate | optional BAI path. The app will show the normalized names in the generated script and stage them under renamed_bams/ without changing the source files."),
            textAreaInput("experimental_bam_manifest", "Experimental/treatment BAMs (pipeline control_bams group)", value = "", rows = 5,
                          placeholder = "/path/sample.bam | H1low | H3K27me3 | r1 | B1"),
            textAreaInput("comparison_bam_manifest", "WT/control comparison BAMs (pipeline wt_bams group)", value = "", rows = 5,
                          placeholder = "/path/sample.bam | Scrm | H3K27me3 | r1 | B1"),
            helpText("The first four output fields cannot contain underscores because the pipeline splits filenames on underscores. An existing .bam.bai or .bai index is required; its contents remain valid after renaming.")
          ),
          radioButtons(
            "read_layout", "Read layout",
            choices = c("Paired end" = "PE", "Single end" = "SE"),
            selected = "PE", inline = TRUE
          ),
          h4("Peak caller"),
          radioButtons(
            "caller", "Caller",
            choices = c("MACS2" = "macs2", "MACS3" = "macs3", "SICER2" = "sicer2"),
            selected = "macs2", inline = TRUE
          ),
          conditionalPanel(
            "input.caller != 'sicer2'",
            selectInput(
              "peak_format", "MACS peak format",
              choices = c("NarrowPeak" = "narrowPeak_data", "BroadPeak" = "broadPeak_data"),
              selected = "narrowPeak_data"
            )
          ),
          conditionalPanel(
            "input.caller == 'sicer2'",
            textInput("control_igg", "Control IgG BAM/BAI glob", value = ""),
            textInput("wt_igg", "WT IgG BAM/BAI glob", value = ""),
            numericInput("sicer2_fdr", "SICER2 FDR", value = 0.3, min = 0, max = 1, step = 0.01),
            numericInput("sicer2_gap_size", "SICER2 gap size (bp)", value = 2000, min = 1),
            numericInput("sicer2_window_size", "SICER2 window size (bp)", value = 200, min = 1)
          ),
          textInput("treatment_name", "Treatment condition label", value = ""),
          numericInput("plot_idr", "Plot IDR threshold", value = 0.05, min = 0, max = 1, step = 0.01),
          numericInput("return_idr", "Returned IDR threshold", value = 1, min = 0, max = 1, step = 0.01),
          selectInput(
            "master_peak", "Peak merge/resizing size",
            choices = c(
              "100 kb" = "masterPeak100kb", "30 kb" = "masterPeak30kb",
              "10 kb" = "masterPeak10kb", "1 kb" = "masterPeak1kb",
              "500 bp" = "masterPeak500bp", "100 bp" = "masterPeak100bp"
            ),
            selected = "masterPeak10kb"
          ),
          selectInput(
            "bigwig_norm", "BigWig normalization",
            choices = c("CPM" = "cpm_bigwig", "Raw" = "raw_bigwig", "RPGC" = "rpgc_bigwig"),
            selected = "cpm_bigwig"
          ),
          numericInput("rpgc_num_effectiveGenomeSize", "RPGC effective genome size", value = 2864785220, min = 1)
        ),
        tabPanel(
          "Additional files",
          p(class = "subtle", "Blank values leave the pipeline's existing file defaults in place. Many defaults are lab-specific; enter paths for your experiment where needed."),
          lapply(names(path_fields), path_fields_ui)
        ),
        tabPanel(
          "Analysis and plots",
          checkboxInput("atac_analysis", "Enable additional ATAC analysis", value = FALSE),
          checkboxInput("tss_enrich_atac", "Calculate ATAC TSS enrichment", value = FALSE),
          checkboxInput("make_html_report", "Request MultiQC HTML report", value = FALSE),
          checkboxInput("dups_log_enabled", "Use duplicate logs from run_dir/dup_info", value = FALSE),
          helpText("Current pipeline behavior forces the MultiQC condition on and reads duplicate logs from ./dup_info when enabled."),
          h4("Nextflow task resources"),
          textInput("task_partition", "Nextflow task partition", value = "hpc_l40_b"),
          selectInput("executor", "Nextflow executor", choices = c("slurm", "local"), selected = "slurm")
        )
      )
      )
    ),
    mainPanel(
      width = 8,
      tabsetPanel(
        id = "main_tabs",
        tabPanel(
          "Job",
          h4(textOutput("status")),
          verbatimTextOutput("job_info"),
          h4("Current Nextflow activity"),
          verbatimTextOutput("process_activity"),
          p(class = "subtle", "Updated from the latest Nextflow progress table in the SLURM output file."),
          h4("SLURM commands visible to this R session"),
          verbatimTextOutput("scheduler_tools")
        ),
        tabPanel(
          "Generated script",
          verbatimTextOutput("script_preview"),
          uiOutput("submit_button_ui"),
          p(class = "subtle", "This runs the displayed SBATCH script with sbatch. It works with either the slurm or local Nextflow task executor setting.")
        ),
        tabPanel("Pipeline log", verbatimTextOutput("pipeline_log")),
        tabPanel("Run outputs", uiOutput("run_outputs")),
        tabPanel("Pipeline README", uiOutput("pipeline_readme_content")),
        tabPanel("Shiny app README", uiOutput("shiny_readme_content")),
        tabPanel("Nextflow report", uiOutput("nextflow_report_content")),
        tabPanel(
          "Plot dashboard",
          checkboxInput("ai_plot_captions", "Generate AI captions for plots", value = FALSE),
          p(class = "subtle", paste(
            "Only plots under heatmaps/ and nextflow_R_script_outputs/ are sent for captions.",
            "The caption uses the matching Nextflow task script, input names, and run parameters. Captions are saved and reused on resume."
          )),
          actionButton("retry_captions", "Retry failed captions"),
          uiOutput("caption_setup_status"),
          uiOutput("plot_gallery")
        )
      )
    )
  )
)

read_nextflow_activity <- function(path, max_bytes = 524288L) {
  if (is.null(path) || !file.exists(path)) {
    return("Waiting for the SLURM output file and Nextflow to start.")
  }

  size <- file.info(path)$size
  if (is.na(size) || size <= 0) {
    return("SLURM job accepted; waiting for Nextflow progress output.")
  }

  con <- tryCatch(file(path, open = "rb"), error = function(e) NULL)
  if (is.null(con)) return("Unable to read the SLURM output file yet.")
  on.exit(close(con), add = TRUE)
  start <- max(0, size - max_bytes)
  if (start > 0) seek(con, where = start, origin = "start")
  raw <- tryCatch(readBin(con, what = "raw", n = as.integer(min(size, max_bytes))),
                  error = function(e) raw())
  if (!length(raw)) return("Waiting for Nextflow progress output.")

  log_text <- rawToChar(raw)
  log_text <- gsub("\\033\\[[0-9;?]*[ -/]*[@-~]", "", log_text, perl = TRUE)
  log_text <- gsub("\r", "\n", log_text)
  lines <- trimws(unlist(strsplit(log_text, "\n", fixed = TRUE), use.names = FALSE))
  is_progress <- grepl("^executor[[:space:]]*>", lines) |
    grepl("^\\[[^]]+\\][[:space:]].*", lines)
  progress <- unique(lines[is_progress & nzchar(lines)])
  if (!length(progress)) {
    return("Nextflow has started; no process progress table has been written yet.")
  }
  paste(tail(progress, 30L), collapse = "\n")
}

shell_words <- function(text) {
  chars <- strsplit(text, "", fixed = TRUE)[[1]]
  words <- character()
  current <- ""
  quote <- ""
  escaped <- FALSE
  started <- FALSE
  for (char in chars) {
    if (escaped) {
      current <- paste0(current, char)
      escaped <- FALSE
      started <- TRUE
    } else if (quote == "'") {
      if (char == "'") quote <- "" else current <- paste0(current, char)
      started <- TRUE
    } else if (quote == '"') {
      if (char == '"') quote <- "" else if (char == "\\") escaped <- TRUE else current <- paste0(current, char)
      started <- TRUE
    } else if (char == "\\") {
      escaped <- TRUE
      started <- TRUE
    } else if (char %in% c("'", '"')) {
      quote <- char
      started <- TRUE
    } else if (grepl("[[:space:]]", char)) {
      if (started) {
        words <- c(words, current)
        current <- ""
        started <- FALSE
      }
    } else {
      current <- paste0(current, char)
      started <- TRUE
    }
  }
  if (nzchar(quote) || escaped) stop("The script has an unmatched quote or escape.")
  if (started) words <- c(words, current)
  words
}

parse_generated_script <- function(script_path) {
  if (!file.exists(script_path) || dir.exists(script_path)) stop("Select an existing SBATCH script file.")
  lines <- readLines(script_path, warn = FALSE)
  if (!any(grepl("^#SBATCH[[:space:]]", trimws(lines)))) stop("The selected file does not contain SBATCH directives.")

  get_directive <- function(name) {
    hit <- grep(paste0("^#SBATCH[[:space:]]+--", name, "="), trimws(lines), value = TRUE)
    if (!length(hit)) return("")
    sub(paste0("^#SBATCH[[:space:]]+--", name, "="), "", trimws(hit[[1]]))
  }
  command_start <- which(vapply(lines, function(line) {
    part <- trimws(line)
    if (grepl("\\\\[[:space:]]*$", part)) part <- sub("\\\\[[:space:]]*$", "", part)
    words <- tryCatch(shell_words(part), error = function(e) character())
    if (length(words) && identical(words[[1]], "exec")) words <- words[-1]
    length(words) >= 2L && identical(words[[1]], "nextflow") && identical(words[[2]], "run")
  }, logical(1)))
  if (length(command_start) != 1L) stop("Could not find one `nextflow run` command in the script.")
  first <- command_start[[1]]
  last <- first
  command <- character()
  repeat {
    part <- trimws(lines[[last]])
    continues <- grepl("\\\\[[:space:]]*$", part)
    if (continues) part <- sub("\\\\[[:space:]]*$", "", part)
    command <- c(command, part)
    if (!continues) break
    last <- last + 1L
    if (last > length(lines)) stop("Nextflow command ends with an unfinished line continuation.")
  }
  tokens <- shell_words(paste(command, collapse = " "))
  if (identical(tokens[[1]], "exec")) tokens <- tokens[-1]
  if (length(tokens) < 3L || !identical(tokens[[1]], "nextflow") || !identical(tokens[[2]], "run")) {
    stop("The script must run Nextflow using `nextflow run <pipeline.nf>`.")
  }

  params <- list()
  profile <- ""
  resume_id <- ""
  i <- 4L
  while (i <= length(tokens)) {
    token <- tokens[[i]]
    if (token == "-profile" && i < length(tokens)) {
      profile <- tokens[[i + 1L]]
      i <- i + 2L
    } else if (token == "-resume") {
      if (i < length(tokens) && !startsWith(tokens[[i + 1L]], "--")) {
        resume_id <- tokens[[i + 1L]]
        i <- i + 2L
      } else {
        resume_id <- TRUE
        i <- i + 1L
      }
    } else if (startsWith(token, "--")) {
      key <- substring(token, 3L)
      if (!nzchar(key)) stop("Found an empty Nextflow parameter name.")
      value <- TRUE
      if (i < length(tokens) && !startsWith(tokens[[i + 1L]], "--")) {
        value <- tokens[[i + 1L]]
        i <- i + 1L
      }
      params[[key]] <- value
      i <- i + 1L
    } else {
      stop(paste("Unrecognized argument in Nextflow command:", token))
    }
  }

  shell_line <- function(prefix) {
    idx <- grep(paste0("^[[:space:]]*", prefix, "[[:space:]]+"), lines)
    if (!length(idx)) return("")
    words <- shell_words(trimws(lines[[idx[[1]]]]))
    if (length(words) >= 2L) words[[2L]] else ""
  }
  run_dir <- shell_line("cd")
  if (!nzchar(run_dir)) run_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
  bashrc <- shell_line("source")
  conda_line <- grep("^[[:space:]]*conda activate[[:space:]]+", lines, value = TRUE)
  conda_env <- if (length(conda_line)) shell_words(trimws(conda_line[[1]]))[[3]] else "nextflow_three"

  list(
    lines = lines, command_tokens = tokens, command_first = first, command_last = last,
    params = params, pipeline = tokens[[3]], profile = profile, resume_id = resume_id,
    run_dir = normalizePath(path.expand(run_dir), mustWork = TRUE), bashrc = bashrc, conda_env = conda_env,
    job_name = get_directive("job-name"), driver_time = get_directive("time"),
    driver_memory = get_directive("mem"), driver_cpus = get_directive("cpus-per-task"),
    driver_partition = get_directive("partition"), slurm_account = get_directive("account"),
    slurm_output = get_directive("output"), slurm_error = get_directive("error")
  )
}

server <- function(input, output, session) {
  caption_preferences <- new.env(parent = emptyenv())
  caption_preferences$enabled <- FALSE

  state <- reactiveValues(
    status = "Ready",
    info = "Fill in run settings, then generate the SBATCH script.",
    script = "",
    script_path = NULL,
    run_dir = NULL,
    job_id = NULL,
    submit_process = NULL,
    submit_metadata = NULL,
    output_log = NULL,
    error_log = NULL,
    resume_stdout_pattern = NULL,
    resume_stderr_pattern = NULL,
    resource_prefix = NULL,
    files = list(),
    ready_outputs = character(),
    detected_plots = character(),
    plot_directories = character(),
    plot_states = list(),
    ready_plots = character(),
    run_params = list(),
    pipeline_path = NULL,
    captions = list(),
    caption_queue = character(),
    caption_jobs = list(),
    caption_task_keys = list(),
    caption_enqueued_at = list(),
    file_observations = list(),
    caption_service_error = "",
    activity = "Submit a run to see live Nextflow process activity."
  )
  plot_directory_outputs <- new.env(parent = emptyenv())
  `%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

  notify_error <- function(message) {
    state$status <- "Needs attention"
    state$info <- message
    showNotification(message, type = "error", duration = NULL)
  }

  sh_quote <- function(value) {
    as.character(shQuote(as.character(value), type = "sh"))
  }

  shell_arg <- function(value) {
    value <- as.character(value)
    if (!nzchar(value)) return("''")
    if (grepl("^[A-Za-z0-9_./:@%+=,-]+$", value)) value else sh_quote(value)
  }

  resolve_slurm_log <- function(pattern, job_id, run_dir, fallback) {
    if (is.null(pattern) || !nzchar(pattern)) pattern <- fallback
    pattern <- gsub("%j", job_id, pattern, fixed = TRUE)
    pattern <- gsub("%A", job_id, pattern, fixed = TRUE)
    if (grepl("^/", path.expand(pattern))) path.expand(pattern) else file.path(run_dir, path.expand(pattern))
  }

  caption_root <- function() file.path(state$run_dir, ".shiny_plot_captions")

  is_caption_eligible <- function(plot_file) {
    if (is.null(state$run_dir)) return(FALSE)
    normalized_run <- gsub("\\\\", "/", normalizePath(state$run_dir, mustWork = FALSE))
    normalized_plot <- gsub("\\\\", "/", normalizePath(plot_file, mustWork = FALSE))
    relative_plot <- substring(normalized_plot, nchar(normalized_run) + 2L)
    grepl("^(heatmaps|nextflow_R_script_outputs)(/|$)", relative_plot)
  }

  caption_paths <- function(plot_file) {
    if (!dir.exists(caption_root())) dir.create(caption_root(), recursive = TRUE, showWarnings = FALSE)
    relative_path <- substring(plot_file, nchar(state$run_dir) + 2L)
    relative_id <- substr(gsub("[^A-Za-z0-9_.-]+", "_", relative_path), 1L, 120L)
    info <- file.info(plot_file)
    signature <- paste(info$size, as.numeric(info$mtime), sep = "_")
    plot_id <- paste0(relative_id, "_", signature)
    list(
      id = plot_id,
      text = file.path(caption_root(), paste0(plot_id, ".txt")),
      error = file.path(caption_root(), paste0(plot_id, ".error")),
      request = file.path(caption_root(), paste0(plot_id, ".json")),
      log = file.path(caption_root(), paste0(plot_id, ".log"))
    )
  }

  make_plot_context <- function(plot_file) {
    params <- state$run_params
    relevant_keys <- names(params)[!grepl("^(hpc_|slurm_|driver_|plot_pdf|scaled_pdf|scale_plot)", names(params))]
    param_lines <- vapply(relevant_keys, function(key) {
      value <- as.character(params[[key]])
      if (grepl("/", value, fixed = TRUE)) value <- sub("^.*/", "", value)
      paste0(key, " = ", value)
    }, character(1))
    siblings <- list.files(dirname(plot_file), full.names = FALSE)
    siblings <- head(siblings[!grepl("\\.(png|pdf)$", siblings, ignore.case = TRUE)], 30L)

    paste(
      "Plot filename:", basename(plot_file),
      "Current pipeline activity:", state$activity,
      "Published folder relative to run:",
      substring(dirname(plot_file), nchar(state$run_dir) + 2L),
      "Run parameters from the generated Nextflow command:",
      paste(param_lines, collapse = "\n"),
      "Other published files beside this plot:", paste(siblings, collapse = ", "),
      sep = "\n\n"
    )
  }

  caption_task_key <- function(plot_file) {
    cached <- state$caption_task_keys[[plot_file]]
    if (!is.null(cached)) return(cached)
    work_root <- file.path(state$run_dir, "work")
    matches <- if (dir.exists(work_root)) {
      unique(dirname(Sys.glob(file.path(work_root, "*", "*", basename(plot_file)))))
    } else character()
    matches <- matches[file.exists(file.path(matches, ".command.sh"))]
    if (length(matches) > 1L) {
      published_md5 <- unname(tools::md5sum(plot_file))
      same <- vapply(matches, function(task_dir) {
        task_output <- file.path(task_dir, basename(plot_file))
        file.exists(task_output) && identical(unname(tools::md5sum(task_output)), published_md5)
      }, logical(1))
      if (any(same)) matches <- matches[same]
    }
    key <- if (length(matches)) normalizePath(matches[[1]], mustWork = FALSE) else
      paste0("unmatched:", normalizePath(plot_file, mustWork = FALSE))
    state$caption_task_keys[[plot_file]] <- key
    key
  }

  caption_batch_context <- function(plot_files) {
    context <- make_plot_context(plot_files[[1]])
    paste(context,
          "Other plots produced by this same Nextflow task:",
          paste(basename(plot_files), collapse = ", "),
          sep = "\n\n")
  }

  running_caption_plots <- function(jobs = state$caption_jobs) {
    unique(unlist(lapply(jobs, function(worker) attr(worker, "plot_files") %||% character()),
                  use.names = FALSE))
  }

  refresh_caption_cache <- function(plot_files) {
    for (plot_file in plot_files) {
      paths <- caption_paths(plot_file)
      if (file.exists(paths$text)) {
        caption <- paste(readLines(paths$text, warn = FALSE), collapse = "\n")
        state$captions[[plot_file]] <- list(status = "ready", text = caption)
      } else if (file.exists(paths$error)) {
        err <- paste(readLines(paths$error, warn = FALSE), collapse = "\n")
        state$captions[[plot_file]] <- list(status = "error", text = err)
      } else if (is.null(state$captions[[plot_file]]) ||
                 !state$captions[[plot_file]]$status %in% c("pending", "running")) {
        state$captions[[plot_file]] <- list(status = "waiting", text = "")
      }
    }
  }

  queue_missing_captions <- function(plot_files, enabled = FALSE) {
    if (!isTRUE(enabled) || !nzchar(Sys.getenv("NEXPCP_OPENAI_API_KEY", unset = ""))) return()
    plot_files <- plot_files[vapply(plot_files, is_caption_eligible, logical(1))]
    if (!length(plot_files)) return()
    # Prioritize the newest plots so the current run's results receive captions
    # before older plots found during a resume scan.
    plot_info <- file.info(plot_files)
    plot_files <- plot_files[order(plot_info$mtime, decreasing = TRUE, na.last = TRUE)]
    refresh_caption_cache(plot_files)
    running <- running_caption_plots()
    for (plot_file in plot_files) {
      paths <- caption_paths(plot_file)
      if (file.exists(paths$text) || file.exists(paths$error) || plot_file %in% running) next
      if (!plot_file %in% state$caption_queue) {
        state$caption_queue <- c(state$caption_queue, plot_file)
        state$caption_enqueued_at[[plot_file]] <- Sys.time()
        state$captions[[plot_file]] <- list(status = "queued", text = "")
      }
    }
    if (length(state$caption_queue) > 1L) {
      queued_info <- file.info(state$caption_queue)
      state$caption_queue <- state$caption_queue[
        order(queued_info$mtime, decreasing = TRUE, na.last = TRUE)
      ]
    }
  }

  service_caption_jobs <- function() {
    jobs <- state$caption_jobs
    for (job_id in names(jobs)) {
      worker <- jobs[[job_id]]
      if (!worker$is_alive()) {
        # stdout/stderr are written directly to the worker log file, so there
        # are no captured streams to drain here. poll_io() also requires a
        # timeout argument in current processx releases.
        worker$wait(timeout = 0)
        plot_files <- attr(worker, "plot_files") %||% character()
        for (plot_file in plot_files) {
          paths <- caption_paths(plot_file)
          if (file.exists(paths$text)) {
            state$captions[[plot_file]] <- list(
              status = "ready", text = paste(readLines(paths$text, warn = FALSE), collapse = "\n")
            )
          } else {
            message <- if (file.exists(paths$error)) paste(readLines(paths$error, warn = FALSE), collapse = "\n") else
              paste("Caption worker exited without writing a caption. See", paths$log)
            state$captions[[plot_file]] <- list(status = "error", text = message)
          }
        }
        jobs[[job_id]] <- NULL
      }
    }
    state$caption_jobs <- jobs

    while (length(state$caption_jobs) < 4L && length(state$caption_queue)) {
      queue <- state$caption_queue
      queue <- queue[file.exists(queue)]
      state$caption_queue <- queue
      if (!length(queue)) break

      first_plot <- queue[[1]]
      task_key <- caption_task_key(first_plot)
      same_task <- queue[vapply(queue, function(path) identical(caption_task_key(path), task_key), logical(1))]
      batch_size <- 8L
      enqueued <- state$caption_enqueued_at[[first_plot]] %||% Sys.time()
      # Briefly coalesce task outputs that arrive in separate publishDir copies.
      # A full batch starts immediately; smaller groups start after this window.
      if (length(same_task) < batch_size &&
          as.numeric(difftime(Sys.time(), enqueued, units = "secs")) < 3) {
        matured <- vapply(queue, function(path) {
          queued_at <- state$caption_enqueued_at[[path]] %||% Sys.time()
          as.numeric(difftime(Sys.time(), queued_at, units = "secs")) >= 3
        }, logical(1))
        other_matured <- which(matured & vapply(queue, function(path) !identical(caption_task_key(path), task_key), logical(1)))
        if (!length(other_matured)) break
        first_plot <- queue[[other_matured[[1]]]]
        task_key <- caption_task_key(first_plot)
        same_task <- queue[vapply(queue, function(path) identical(caption_task_key(path), task_key), logical(1))]
      }
      batch <- head(same_task, batch_size)
      state$caption_queue <- setdiff(state$caption_queue, batch)
      state$caption_enqueued_at[batch] <- rep(list(NULL), length(batch))
      batch <- batch[vapply(batch, function(path) {
        file.exists(path) && !file.exists(caption_paths(path)$text) && !file.exists(caption_paths(path)$error)
      }, logical(1))]
      if (!length(batch)) next

      batch_ids <- paste0("P", seq_along(batch))
      batch_paths <- lapply(batch, caption_paths)
      request_path <- batch_paths[[1]]$request
      request <- list(
        run_dir = normalizePath(state$run_dir, mustWork = TRUE),
        context = caption_batch_context(batch),
        plots = lapply(seq_along(batch), function(i) list(
          id = batch_ids[[i]],
          plot_path = normalizePath(batch[[i]], mustWork = TRUE),
          caption_path = batch_paths[[i]]$text,
          error_path = batch_paths[[i]]$error,
          filename = basename(batch[[i]])
        ))
      )
      jsonlite::write_json(request, request_path, auto_unbox = TRUE, pretty = FALSE)
      pipeline_dir <- if (!is.null(state$pipeline_path)) dirname(state$pipeline_path) else app_dir
      worker_candidates <- c(file.path(pipeline_dir, "shiny_gui", "caption_worker.R"),
                             file.path(app_dir, "shiny_gui", "caption_worker.R"),
                             file.path(app_dir, "caption_worker.R"))
      worker_script <- worker_candidates[file.exists(worker_candidates)][1]
      if (is.na(worker_script)) {
        message <- "Cannot locate shiny_gui/caption_worker.R in the pipeline checkout."
        for (i in seq_along(batch)) {
          state$captions[[batch[[i]]]] <- list(status = "error", text = message)
          writeLines(message, batch_paths[[i]]$error, useBytes = TRUE)
        }
        next
      }
      rscript <- Sys.which("Rscript")
      if (!nzchar(rscript)) {
        message <- "Rscript is not available in the Shiny session PATH."
        for (i in seq_along(batch)) {
          state$captions[[batch[[i]]]] <- list(status = "error", text = message)
          writeLines(message, batch_paths[[i]]$error, useBytes = TRUE)
        }
        next
      }
      for (plot_file in batch) state$captions[[plot_file]] <- list(status = "running", text = "Analyzing this plot with its sibling plots and shared Nextflow provenance…")
      worker <- tryCatch(processx::process$new(
        rscript, c(worker_script, request_path, batch_paths[[1]]$text), wd = state$run_dir,
        stdout = batch_paths[[1]]$log, stderr = batch_paths[[1]]$log, cleanup = TRUE
      ), error = function(e) e)
      if (inherits(worker, "error")) {
        for (i in seq_along(batch)) {
          state$captions[[batch[[i]]]] <- list(status = "error", text = conditionMessage(worker))
          writeLines(conditionMessage(worker), batch_paths[[i]]$error, useBytes = TRUE)
        }
        next
      }
      attr(worker, "plot_files") <- batch
      job_id <- paste0(batch_paths[[1]]$id, "_batch_", as.integer(Sys.time()))
      state$caption_jobs[[job_id]] <- worker
    }
  }

  submit_script <- function(script_path, run_dir, stdout_pattern = NULL, stderr_pattern = NULL) {
    if (!is.null(state$submit_process)) {
      notify_error("An sbatch submission is already in progress. Wait for its result before submitting another script.")
      return(FALSE)
    }
    stdout_file <- tempfile("shiny_sbatch_", fileext = ".out")
    stderr_file <- tempfile("shiny_sbatch_", fileext = ".err")
    process <- tryCatch(
      processx::process$new("sbatch", args = script_path, wd = run_dir,
                            stdout = stdout_file, stderr = stderr_file, cleanup = TRUE),
      error = function(e) e
    )
    if (inherits(process, "error")) {
      unlink(c(stdout_file, stderr_file))
      notify_error(paste("Could not start sbatch:", conditionMessage(process)))
      return(FALSE)
    }
    state$submit_process <- process
    state$submit_metadata <- list(
      stdout_file = stdout_file, stderr_file = stderr_file,
      run_dir = run_dir, stdout_pattern = stdout_pattern, stderr_pattern = stderr_pattern
    )
    state$status <- "Submitting to SLURM…"
    state$activity <- "The app is waiting for sbatch to return a job ID."
    state$info <- paste("Submitting script:", script_path, "\nRun folder:", run_dir)
    TRUE
  }

  poll_submit_process <- function() {
    process <- state$submit_process
    metadata <- state$submit_metadata
    if (is.null(process) || is.null(metadata) || process$is_alive()) return(invisible(NULL))
    process$wait(timeout = 0)
    exit_status <- process$get_exit_status()
    read_capture <- function(path) {
      if (!file.exists(path)) return("")
      paste(tryCatch(readLines(path, warn = FALSE), error = function(e) character()), collapse = "\n")
    }
    stdout <- read_capture(metadata$stdout_file)
    stderr <- read_capture(metadata$stderr_file)
    unlink(c(metadata$stdout_file, metadata$stderr_file))
    state$submit_process <- NULL
    state$submit_metadata <- NULL

    if (is.null(exit_status) || exit_status != 0L) {
      notify_error(paste("sbatch failed:", if (nzchar(trimws(stderr))) trimws(stderr) else
        paste("process exited with status", exit_status %||% "unknown")))
      return(invisible(NULL))
    }
    match <- regmatches(stdout, regexec("Submitted batch job ([0-9]+)", stdout))[[1]]
    if (length(match) < 2L) {
      notify_error(paste("sbatch returned an unexpected response:", trimws(stdout)))
      return(invisible(NULL))
    }
    state$job_id <- match[[2L]]
    state$output_log <- resolve_slurm_log(metadata$stdout_pattern, state$job_id, metadata$run_dir,
                                          paste0("slurm-%j.out"))
    state$error_log <- resolve_slurm_log(metadata$stderr_pattern, state$job_id, metadata$run_dir,
                                         paste0("slurm-%j.err"))
    state$status <- "Submitted"
    state$activity <- paste("SLURM accepted job", state$job_id, "; waiting for Nextflow progress output.")
    state$info <- paste("SLURM job:", state$job_id, "\nRun folder:", metadata$run_dir,
                        "\nSLURM stdout:", state$output_log, "\nSLURM stderr:", state$error_log)
    showNotification(paste("Submitted SLURM job", state$job_id), type = "message")
    invisible(NULL)
  }

  list_run_outputs <- function(root) {
    walk <- function(directory) {
      entries <- list.files(directory, all.files = TRUE, no.. = TRUE, full.names = TRUE)
      found <- character()
      for (entry in entries) {
        if (dir.exists(entry)) {
          if (basename(entry) %in% c("work", ".nextflow", ".shiny_plot_captions")) next
          found <- c(found, walk(entry))
        } else if (file.exists(entry)) {
          found <- c(found, entry)
        }
      }
      found
    }
    walk(root)
  }

  refresh_run_outputs <- function(captions_enabled = caption_preferences$enabled) {
    if (is.null(state$run_dir) || !dir.exists(state$run_dir)) return(invisible(NULL))
    candidates <- list_run_outputs(state$run_dir)
    ready_outputs <- character()
    plot_exts <- c("png", "pdf")
    detected_plots <- candidates[tolower(tools::file_ext(candidates)) %in% plot_exts]
    normalized_detected <- gsub("\\\\", "/", detected_plots)
    detected_plots <- detected_plots[!grepl("(^|/)(scaled_plot_pdfs|scaled_pdfs)(/|$)", normalized_detected)]
    next_plot_states <- list()
    for (file in candidates) {
      info <- file.info(file)
      is_plot <- tolower(tools::file_ext(file)) %in% plot_exts && file %in% detected_plots
      if (is.na(info$size) || info$size <= 0) {
        if (is_plot) next_plot_states[[file]] <- "writing"
        next
      }
      signature <- paste(info$size, as.numeric(info$mtime), sep = "_")
      previous <- state$file_observations[[file]]
      state$file_observations[[file]] <- signature
      # publishDir may still be copying a file when it first appears. Wait
      # for the same size and modification time on a later poll before
      # exposing it or handing it to the caption worker.
      if (is.null(previous) || !identical(previous, signature)) {
        if (is_plot) next_plot_states[[file]] <- "copying"
        next
      }
      state$files[[file]] <- list(
        size = info$size,
        mtime = info$mtime,
        signature = signature,
        relative = substring(file, nchar(state$run_dir) + 2L)
      )
      ready_outputs <- c(ready_outputs, file)
      if (is_plot) next_plot_states[[file]] <- "ready"
    }
    state$detected_plots <- detected_plots
    state$plot_states <- next_plot_states
    detected_plot_directories <- if (length(detected_plots)) {
      sort(unique(dirname(substring(detected_plots, nchar(state$run_dir) + 2L))))
    } else {
      character()
    }
    if (!identical(state$plot_directories, detected_plot_directories)) {
      register_plot_directory_outputs(detected_plot_directories)
      state$plot_directories <- detected_plot_directories
    }
    state$ready_outputs <- ready_outputs
    plot_files <- ready_outputs[tolower(tools::file_ext(ready_outputs)) %in% plot_exts]
    # Ignore outputs from earlier PDF text scaling runs in the plot dashboard.
    normalized_plot_paths <- gsub("\\\\", "/", plot_files)
    state$ready_plots <- plot_files[!grepl("(^|/)(scaled_plot_pdfs|scaled_pdfs)(/|$)", normalized_plot_paths)]
    queue_missing_captions(state$ready_plots, enabled = captions_enabled)
    invisible(ready_outputs)
  }

  select_main_tab <- function(tab) {
    session$onFlushed(function() {
      updateTabsetPanel(session, "main_tabs", selected = tab)
    }, once = TRUE)
  }

  resource_url <- function(prefix, relative_path) {
    base_path <- session$clientData$url_pathname
    if (is.null(base_path) || !nzchar(base_path)) base_path <- "/"
    base_path <- sub("[?#].*$", "", base_path)
    if (!endsWith(base_path, "/")) base_path <- paste0(base_path, "/")
    encoded_path <- paste(
      vapply(strsplit(relative_path, "/", fixed = TRUE)[[1]],
             function(part) utils::URLencode(part, reserved = TRUE), character(1)),
      collapse = "/"
    )
    paste0(base_path, prefix, "/", encoded_path)
  }

  register_plot_directory_outputs <- function(directories) {
    for (relative_dir in directories) {
      if (exists(relative_dir, envir = plot_directory_outputs, inherits = FALSE)) next
      output_id <- paste0(
        "plot_dir_gallery_",
        paste(sprintf("%04x", utf8ToInt(relative_dir)), collapse = "")
      )
      assign(relative_dir, output_id, envir = plot_directory_outputs)
      local({
        selected_directory <- relative_dir
        selected_output_id <- output_id
        output[[selected_output_id]] <- renderUI({
          if (!identical(input$plot_directory_tabs, selected_directory)) return(NULL)
          all_plots <- state$detected_plots
          relative_paths <- substring(all_plots, nchar(state$run_dir) + 2L)
          selected_files <- all_plots[dirname(relative_paths) == selected_directory]
          if (!length(selected_files)) {
            return(div(class = "subtle", "No plots are currently published in this directory."))
          }
          render_plot_cards(rev(selected_files))
        })
      })
    }
  }

  render_plot_cards <- function(files) {
    prefix <- state$resource_prefix
    cards <- lapply(files, function(file) {
      plot_state <- state$plot_states[[file]] %||% "copying"
      relative_path <- substring(file, nchar(state$run_dir) + 2L)
      if (!identical(plot_state, "ready")) {
        progress_text <- if (identical(plot_state, "writing")) {
          "This plot file has been found and the pipeline is writing it. The app will display it after the file is complete."
        } else {
          "This plot file has been found. The app is checking that publishing has finished; it will display the plot once the file is stable."
        }
        return(div(class = "plot-card", h4(basename(file)),
                   p(class = "subtle", relative_path), p(progress_text)))
      }

      meta <- state$files[[file]]
      cache_version <- utils::URLencode(meta$signature, reserved = TRUE)
      url <- paste0(resource_url(prefix, relative_path), "?v=", cache_version)
      ext <- tolower(tools::file_ext(file))
      caption <- state$captions[[file]]
      if (is.null(caption)) caption <- list(status = "waiting", text = "")
      caption_content <- if (!is_caption_eligible(file)) {
        "AI captions are generated only for plots published under heatmaps/ or nextflow_R_script_outputs/."
      } else if (identical(caption$status, "ready")) {
        caption$text
      } else if (identical(caption$status, "error")) {
        paste("Could not generate a caption:", caption$text)
      } else if (identical(caption$status, "running")) {
        "Analyzing the plot and its Nextflow task provenance…"
      } else if (identical(caption$status, "queued")) {
        "Queued for AI analysis…"
      } else if (isTRUE(input$ai_plot_captions) && !nzchar(Sys.getenv("NEXPCP_OPENAI_API_KEY", unset = ""))) {
        "Set NEXPCP_OPENAI_API_KEY in the R session and restart the app to generate an AI caption."
      } else if (isTRUE(input$ai_plot_captions)) {
        "Waiting for AI analysis…"
      } else {
        "AI caption not generated. Enable AI captions above to analyze this plot."
      }
      plot_view <- if (ext == "png") {
        tags$img(src = url, alt = basename(file))
      } else {
        tags$iframe(src = url, title = basename(file))
      }
      div(class = "plot-card", h4(basename(file)), p(class = "subtle", relative_path), plot_view,
          div(class = "plot-caption", strong("AI caption: "), caption_content))
    })
    do.call(tagList, cards)
  }

  populate_form_from_script <- function(parsed) {
    p <- parsed$params
    value <- function(key, default = "") {
      item <- p[[key]]
      if (is.null(item) || identical(item, TRUE)) default else as.character(item)
    }
    flag <- function(key, default = FALSE) {
      item <- p[[key]]
      if (is.null(item)) default else if (is.logical(item)) isTRUE(item) else tolower(as.character(item)) %in% c("true", "1", "yes")
    }
    updateTextInput(session, "pipeline_path", value = parsed$pipeline)
    updateTextInput(session, "bashrc_path", value = parsed$bashrc)
    updateTextInput(session, "conda_env", value = parsed$conda_env)
    updateTextInput(session, "run_root", value = dirname(parsed$run_dir))
    updateTextInput(session, "run_label", value = basename(parsed$run_dir))
    updateTextInput(session, "job_name", value = parsed$job_name)
    updateTextInput(session, "driver_time", value = parsed$driver_time)
    updateTextInput(session, "driver_memory", value = parsed$driver_memory)
    suppressWarnings(updateNumericInput(session, "driver_cpus", value = as.numeric(parsed$driver_cpus)))
    updateTextInput(session, "driver_partition", value = parsed$driver_partition)
    updateTextInput(session, "slurm_account", value = sub("^-A[[:space:]]*", "", parsed$slurm_account))

    updateTextInput(session, "control_bams", value = value("control_bams"))
    updateTextInput(session, "other_control_bams", value = value("other_control_bams", other_control_bams_default))
    updateTextInput(session, "wt_bams", value = value("wt_bams"))
    updateRadioButtons(session, "read_layout", selected = if (flag("SE")) "SE" else "PE")
    caller <- if (flag("sicer2")) "sicer2" else if (flag("macs3")) "macs3" else "macs2"
    updateRadioButtons(session, "caller", selected = caller)
    updateSelectInput(session, "peak_format", selected = if (flag("broadPeak_data")) "broadPeak_data" else "narrowPeak_data")
    updateTextInput(session, "control_igg", value = value("control_igg"))
    updateTextInput(session, "wt_igg", value = value("wt_igg"))
    suppressWarnings(updateNumericInput(session, "sicer2_fdr", value = as.numeric(value("sicer2_fdr", "0.3"))))
    suppressWarnings(updateNumericInput(session, "sicer2_gap_size", value = as.numeric(value("sicer2_gap_size", "2000"))))
    suppressWarnings(updateNumericInput(session, "sicer2_window_size", value = as.numeric(value("sicer2_window_size", "200"))))
    updateTextInput(session, "treatment_name", value = value("treatment_name"))
    suppressWarnings(updateNumericInput(session, "plot_idr", value = as.numeric(value("plot_idr", "0.05"))))
    suppressWarnings(updateNumericInput(session, "return_idr", value = as.numeric(value("return_idr", "1"))))
    peak_sizes <- c("masterPeak100kb", "masterPeak30kb", "masterPeak10kb", "masterPeak1kb", "masterPeak500bp", "masterPeak100bp")
    selected_peak <- peak_sizes[vapply(peak_sizes, flag, logical(1), default = FALSE)]
    updateSelectInput(session, "master_peak", selected = if (length(selected_peak)) selected_peak[[1]] else "masterPeak10kb")
    norm_types <- c("raw_bigwig", "cpm_bigwig", "rpgc_bigwig")
    selected_norm <- norm_types[vapply(norm_types, flag, logical(1), default = FALSE)]
    updateSelectInput(session, "bigwig_norm", selected = if (length(selected_norm)) selected_norm[[1]] else "cpm_bigwig")
    suppressWarnings(updateNumericInput(session, "rpgc_num_effectiveGenomeSize", value = as.numeric(value("rpgc_num_effectiveGenomeSize", "2864785220"))))

    updateCheckboxInput(session, "make_html_report", value = flag("make_html_report"))
    updateCheckboxInput(session, "atac_analysis", value = flag("atac_analysis"))
    updateCheckboxInput(session, "tss_enrich_atac", value = flag("tss_enrich_atac"))
    updateCheckboxInput(session, "dups_log_enabled", value = flag("dups_log"))
    updateSelectInput(session, "executor", selected = value("hpc_executor", "slurm"))
    updateTextInput(session, "task_partition", value = value("hpc_partition", "hpc_l40_b"))

    for (group in path_fields) {
      for (key in names(group)) updateTextInput(session, key, value = value(key))
    }
  }

  format_nextflow_command <- function(tokens) {
    if (length(tokens) < 3L || !identical(tokens[[1]], "nextflow") || !identical(tokens[[2]], "run")) {
      stop("Cannot format a script without `nextflow run <pipeline.nf>`. ")
    }
    option_lines <- character()
    i <- 4L
    while (i <= length(tokens)) {
      token <- tokens[[i]]
      group <- token
      if (identical(token, "-resume")) {
        # -resume may be standalone or followed by a specific cached run ID.
        if (i < length(tokens) && !startsWith(tokens[[i + 1L]], "-")) {
          group <- c(group, tokens[[i + 1L]])
          i <- i + 1L
        }
      } else if (startsWith(token, "-") && i < length(tokens)) {
        # Nextflow options and pipeline parameters in these scripts take a value.
        group <- c(group, tokens[[i + 1L]])
        i <- i + 1L
      }
      option_lines <- c(option_lines, paste0("  ", paste(vapply(group, shell_arg, character(1)), collapse = " ")))
      i <- i + 1L
    }

    continuation <- paste0(" ", intToUtf8(92L))
    command_start <- paste(vapply(tokens[1:3], shell_arg, character(1)), collapse = " ")
    if (!length(option_lines)) return(command_start)
    c(paste0(command_start, continuation),
      if (length(option_lines) > 1L) paste0(option_lines[-length(option_lines)], continuation),
      option_lines[[length(option_lines)]])
  }

  make_resume_command <- function(tokens) {
    if (!"-resume" %in% tokens) {
      profile_at <- match("-profile", tokens)
      insert_after <- if (!is.na(profile_at) && profile_at < length(tokens)) profile_at + 1L else 3L
      tokens <- append(tokens, "-resume", after = insert_after)
    }
    # Preserve argument order while formatting each Nextflow option on its own
    # continuation line for easy review and editing.
    format_nextflow_command(tokens)
  }

  split_bam_patterns <- function(value) {
    if (is.null(value) || !length(value) || !nzchar(as.character(value)[[1]])) return(character())
    patterns <- unlist(strsplit(gsub("\\r", "", as.character(value)), "[;\\n]+"), use.names = FALSE)
    unique(trimws(patterns[nzchar(trimws(patterns))]))
  }

  merge_bam_patterns <- function(existing, additions) {
    patterns <- unique(c(split_bam_patterns(existing), split_bam_patterns(additions)))
    paste(patterns, collapse = ";")
  }

  replace_command_parameter <- function(tokens, key, value) {
    flag <- paste0("--", key)
    kept <- character()
    i <- 1L
    while (i <= length(tokens)) {
      if (identical(tokens[[i]], flag)) {
        i <- i + 1L
        if (i <= length(tokens) && !startsWith(tokens[[i]], "--")) i <- i + 1L
      } else {
        kept <- c(kept, tokens[[i]])
        i <- i + 1L
      }
    }
    c(kept, flag, value)
  }

  replace_sbatch_directive <- function(lines, key, value) {
    directive_pattern <- paste0("^[[:space:]]*#SBATCH[[:space:]]+--", key, "=")
    hits <- grep(directive_pattern, lines)
    directive <- paste0("#SBATCH --", key, "=", value)
    if (length(hits)) {
      lines[[hits[[1]]]] <- directive
    } else {
      sbatch_lines <- grep("^[[:space:]]*#SBATCH[[:space:]]", lines)
      insert_after <- if (length(sbatch_lines)) max(sbatch_lines) else 0L
      lines <- append(lines, directive, after = insert_after)
    }
    lines
  }

  parse_bam_manifest <- function(manifest, group, group_title) {
    if (is.null(manifest) || !nzchar(trimws(manifest))) return(list())
    lines <- unlist(strsplit(gsub("\\r", "", manifest), "\n", fixed = TRUE), use.names = FALSE)
    lines <- trimws(lines[nzchar(trimws(lines))])
    lapply(seq_along(lines), function(i) {
      fields <- trimws(strsplit(lines[[i]], "|", fixed = TRUE)[[1]])
      if (!(length(fields) %in% c(5L, 6L))) {
        stop(paste0(group_title, " line ", i,
                    " must have 5 fields (BAM | condition | assay/mark | replicate | biological replicate),",
                    " with an optional sixth BAI path."))
      }
      if (any(!nzchar(fields[1:5]))) {
        stop(paste0(group_title, " line ", i, " has an empty required field."))
      }

      source_bam <- normalizePath(path.expand(fields[[1]]), mustWork = TRUE)
      if (!grepl("\\.bam$", source_bam, ignore.case = TRUE) || file.access(source_bam, 4L) != 0L) {
        stop(paste0("BAM file is not readable or does not end in .bam: ", fields[[1]]))
      }
      source_bai <- if (length(fields) == 6L && nzchar(fields[[6]])) {
        normalizePath(path.expand(fields[[6]]), mustWork = TRUE)
      } else {
        bai_candidates <- c(paste0(source_bam, ".bai"), sub("\\.bam$", ".bai", source_bam, ignore.case = TRUE))
        existing_bai <- bai_candidates[file.exists(bai_candidates)]
        if (length(existing_bai)) normalizePath(existing_bai[[1]], mustWork = TRUE) else ""
      }
      if (!nzchar(source_bai) || !file.exists(source_bai) || file.access(source_bai, 4L) != 0L) {
        stop(paste0("No readable BAI index found for ", source_bam,
                    ". Add its BAI path as the optional sixth field or create the index before running."))
      }

      labels <- fields[2:5]
      if (any(!grepl("^[A-Za-z0-9.-]+$", labels))) {
        stop(paste0(group_title, " line ", i,
                    " has an invalid label. Use letters, numbers, dots, or hyphens; do not use underscores."))
      }
      target_stem <- paste(labels, collapse = "_")
      target_bam <- file.path("renamed_bams", group, paste0(target_stem, ".bam"))
      list(
        source_bam = source_bam,
        source_bai = source_bai,
        target_stem = target_stem,
        target_bam = target_bam,
        target_bai = paste0(target_bam, ".bai")
      )
    })
  }

  prepare_bam_rename_plan <- function(enabled, experimental_manifest, comparison_manifest) {
    if (!isTRUE(enabled)) return(list(enabled = FALSE, experimental = list(), comparison = list()))
    experimental <- parse_bam_manifest(
      experimental_manifest, "experimental", "Experimental/treatment BAM mapping"
    )
    comparison <- parse_bam_manifest(
      comparison_manifest, "comparison", "WT/control comparison BAM mapping"
    )
    records <- c(experimental, comparison)
    if (!length(records)) {
      stop("Enter at least one BAM mapping, or turn off PCP filename reordering.")
    }
    target_names <- vapply(records, function(record) basename(record$target_bam), character(1))
    if (anyDuplicated(target_names)) {
      stop("Two BAM rows produce the same normalized filename. Make the four PCP fields unique for every BAM.")
    }
    list(enabled = TRUE, experimental = experimental, comparison = comparison, records = records)
  }

  bam_rename_script_lines <- function(plan) {
    if (!isTRUE(plan$enabled)) return(character())
    lines <- c(
      "# Stage BAMs under PCP field names without modifying the originals.",
      "mkdir -p renamed_bams/experimental renamed_bams/comparison",
      "stage_bam_file() {",
      "  source_file=\"$1\"",
      "  target_file=\"$2\"",
      "  if [[ -e \"$target_file\" || -L \"$target_file\" ]]; then",
      "    if [[ -L \"$target_file\" && \"$(readlink \"$target_file\")\" == \"$source_file\" ]]; then return 0; fi",
      "    if [[ -f \"$target_file\" ]] && cmp -s \"$source_file\" \"$target_file\"; then return 0; fi",
      "    echo \"Refusing to replace a different staged BAM/index: $target_file\" >&2",
      "    return 1",
      "  fi",
      "  ln -s \"$source_file\" \"$target_file\" 2>/dev/null || cp -p \"$source_file\" \"$target_file\"",
      "}",
      ""
    )
    for (record in plan$records) {
      lines <- c(
        lines,
        paste("stage_bam_file", shell_arg(record$source_bam), shell_arg(record$target_bam)),
        paste("stage_bam_file", shell_arg(record$source_bai), shell_arg(record$target_bai))
      )
    }
    c(lines, "")
  }

  validate_form <- function(bam_plan = list(experimental = list(), comparison = list())) {
    if (!nzchar(trimws(input$pipeline_path))) stop("Select the pipeline .nf file.")
    if (!file.exists(input$pipeline_path)) stop("Pipeline file does not exist.")
    if (!nzchar(trimws(input$bashrc_path))) stop("Enter the lab shell setup file path.")
    if (!file.exists(input$bashrc_path)) stop("Lab shell setup file does not exist.")
    if (!nzchar(trimws(input$control_bams)) && !length(bam_plan$experimental)) stop("Enter the experimental BAM/BAI glob or provide renamed experimental BAM mappings.")
    if (!nzchar(trimws(input$wt_bams)) && !length(bam_plan$comparison)) stop("Enter the WT/comparison BAM/BAI glob or provide renamed comparison BAM mappings.")
    if (input$caller == "sicer2" && (!nzchar(input$control_igg) || !nzchar(input$wt_igg))) {
      stop("SICER2 needs both IgG BAM/BAI glob patterns.")
    }
    if (!nzchar(trimws(input$treatment_name))) stop("Enter the treatment condition label.")
    if (!is.finite(input$plot_idr) || !is.finite(input$return_idr)) stop("IDR values must be numeric.")
    if (!nzchar(trimws(input$run_root))) stop("Enter a parent folder for new runs.")
    invisible(TRUE)
  }

  collect_parameters <- function() {
    p <- list(
      control_bams = input$control_bams,
      other_control_bams = if (is.null(input$other_control_bams) || !nzchar(trimws(input$other_control_bams))) {
        other_control_bams_default
      } else {
        trimws(input$other_control_bams)
      },
      wt_bams = input$wt_bams,
      PE = tolower(as.character(input$read_layout == "PE")),
      SE = tolower(as.character(input$read_layout == "SE")),
      macs2 = tolower(as.character(input$caller == "macs2")),
      macs3 = tolower(as.character(input$caller == "macs3")),
      sicer2 = tolower(as.character(input$caller == "sicer2")),
      narrowPeak_data = tolower(as.character(input$caller != "sicer2" && input$peak_format == "narrowPeak_data")),
      broadPeak_data = tolower(as.character(input$caller != "sicer2" && input$peak_format == "broadPeak_data")),
      treatment_name = input$treatment_name,
      plot_idr = as.character(input$plot_idr),
      return_idr = as.character(input$return_idr),
      raw_bigwig = tolower(as.character(input$bigwig_norm == "raw_bigwig")),
      cpm_bigwig = tolower(as.character(input$bigwig_norm == "cpm_bigwig")),
      rpgc_bigwig = tolower(as.character(input$bigwig_norm == "rpgc_bigwig")),
      rpgc_num_effectiveGenomeSize = as.character(input$rpgc_num_effectiveGenomeSize),
      sicer2_fdr = as.character(input$sicer2_fdr),
      sicer2_gap_size = as.character(input$sicer2_gap_size),
      sicer2_window_size = as.character(input$sicer2_window_size),
      masterPeak100kb = tolower(as.character(input$master_peak == "masterPeak100kb")),
      masterPeak30kb = tolower(as.character(input$master_peak == "masterPeak30kb")),
      masterPeak10kb = tolower(as.character(input$master_peak == "masterPeak10kb")),
      masterPeak1kb = tolower(as.character(input$master_peak == "masterPeak1kb")),
      masterPeak500bp = tolower(as.character(input$master_peak == "masterPeak500bp")),
      masterPeak100bp = tolower(as.character(input$master_peak == "masterPeak100bp")),
      make_html_report = tolower(as.character(input$make_html_report)),
      atac_analysis = tolower(as.character(input$atac_analysis)),
      tss_enrich_atac = tolower(as.character(input$tss_enrich_atac)),
      hpc_executor = input$executor,
      hpc_partition = input$task_partition,
      hpc_account = paste("-A", input$slurm_account)
    )

    if (isTRUE(input$dups_log_enabled)) p$dups_log <- "true"
    if (input$caller == "sicer2") {
      p$control_igg <- input$control_igg
      p$wt_igg <- input$wt_igg
    }

    for (group in path_fields) {
      for (key in names(group)) {
        value <- input[[key]]
        if (!is.null(value) && nzchar(trimws(value))) p[[key]] <- trimws(value)
      }
    }
    p
  }

  make_script <- function(run_dir) {
    bam_plan <- prepare_bam_rename_plan(
      isTRUE(input$normalize_bams), input$experimental_bam_manifest, input$comparison_bam_manifest
    )
    validate_form(bam_plan)
    pipeline <- normalizePath(input$pipeline_path, mustWork = TRUE)
    parent <- path.expand(input$run_root)
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    slug <- gsub("[^A-Za-z0-9_-]+", "_", input$run_label)
    timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    run_dir <- file.path(parent, paste0(slug, "_", timestamp))
    suffix <- 1L
    while (dir.exists(run_dir)) {
      run_dir <- file.path(parent, paste0(slug, "_", timestamp, "_", suffix))
      suffix <- suffix + 1L
    }
    dir.create(run_dir, recursive = TRUE)

    job_name <- gsub("[^A-Za-z0-9_-]+", "_", input$job_name)
    if (!nzchar(job_name)) job_name <- "peak_calling"
    if (!grepl("^[A-Za-z0-9_.-]+$", input$driver_partition)) stop("Driver partition contains unsupported characters.")
    if (!grepl("^[0-9]+[KMGTP]?$", input$driver_memory, ignore.case = TRUE)) stop("Memory should look like 20G or 200G.")
    if (!grepl("^[0-9]+(-[0-9]+)?(:[0-9]+){1,2}$", input$driver_time)) stop("Time should look like 24:00:00 or 1-00:00:00.")
    if (!is.finite(input$driver_cpus) || input$driver_cpus < 1) stop("Driver CPUs must be a positive integer.")
    if (!grepl("^[A-Za-z0-9_.-]+$", input$slurm_account)) stop("SLURM account contains unsupported characters.")
    if (!grepl("^[A-Za-z0-9_.-]+$", input$task_partition)) stop("Nextflow partition contains unsupported characters.")

    params <- collect_parameters()
    if (length(bam_plan$experimental)) {
      params$control_bams <- "renamed_bams/experimental/*{bam,bam.bai}"
    }
    if (length(bam_plan$comparison)) {
      params$wt_bams <- "renamed_bams/comparison/*{bam,bam.bai}"
    }
    stage_lines <- bam_rename_script_lines(bam_plan)
    parameter_tokens <- unlist(lapply(names(params), function(key) {
      c(paste0("--", key), as.character(params[[key]]))
    }), use.names = FALSE)
    command_tokens <- c("nextflow", "run", pipeline,
                        "-profile", "peak_calling_analysis", parameter_tokens)
    command_lines <- format_nextflow_command(command_tokens)

    lines <- c(
      "#!/usr/bin/env bash",
      paste0("#SBATCH --job-name=", job_name),
      paste0("#SBATCH --time=", input$driver_time),
      paste0("#SBATCH --mem=", input$driver_memory),
      paste0("#SBATCH --cpus-per-task=", as.integer(input$driver_cpus)),
      paste0("#SBATCH --partition=", input$driver_partition),
      paste0("#SBATCH --account=", input$slurm_account),
      "#SBATCH --output=slurm-%j.out",
      "#SBATCH --error=slurm-%j.err",
      "",
      "set -eo pipefail",
      paste("source", shell_arg(normalizePath(input$bashrc_path, mustWork = TRUE))),
      paste("conda activate", shell_arg(input$conda_env)),
      "set -u",
      paste("cd", shell_arg(normalizePath(run_dir, mustWork = TRUE))),
      "",
      stage_lines,
      command_lines,
      ""
    )
    script_path <- file.path(run_dir, "submit_pipeline.sh")
    writeLines(lines, script_path, useBytes = TRUE)
    Sys.chmod(script_path, mode = "0750")
    list(run_dir = normalizePath(run_dir, mustWork = TRUE), script_path = script_path,
         script = paste(lines, collapse = "\n"), params = params)
  }

  observeEvent(input$generate, {
    tryCatch({
      if (!is.null(state$submit_process)) stop("Wait for the current SLURM submission to finish before generating another run.")
      made <- make_script(NULL)
      state$run_dir <- made$run_dir
      state$run_params <- made$params
      state$pipeline_path <- normalizePath(input$pipeline_path, mustWork = TRUE)
      state$script_path <- made$script_path
      state$script <- made$script
      state$job_id <- NULL
      state$output_log <- NULL
      state$error_log <- NULL
      state$resume_stdout_pattern <- NULL
      state$resume_stderr_pattern <- NULL
      state$files <- list()
      state$ready_outputs <- character()
      state$detected_plots <- character()
      state$plot_directories <- character()
      state$plot_states <- list()
      state$ready_plots <- character()
      state$captions <- list()
      state$caption_queue <- character()
      state$caption_jobs <- list()
      state$caption_task_keys <- list()
      state$caption_enqueued_at <- list()
      state$file_observations <- list()
      state$activity <- "Script generated; waiting for submission."
      state$status <- "Script generated; ready to review and submit"
      state$info <- paste("Script:", made$script_path, "\nRun folder:", made$run_dir)
      old_prefix <- state$resource_prefix
      if (!is.null(old_prefix)) try(shiny::removeResourcePath(old_prefix), silent = TRUE)
      prefix <- paste0("runfiles_", gsub("[^A-Za-z0-9]", "", session$token))
      state$resource_prefix <- prefix
      shiny::addResourcePath(prefix, made$run_dir)
      select_main_tab("Generated script")
      showNotification("SBATCH script generated.", type = "message")
    }, error = function(e) notify_error(conditionMessage(e)))
  })

  observeEvent(input$submit, {
    req(state$script_path, state$run_dir)
    if (!is.null(state$submit_process)) {
      notify_error("The SLURM submission is still in progress. Wait for the job ID before submitting again.")
      return()
    }
    if (!is.null(state$job_id)) {
      notify_error(paste("This script was already submitted as job", state$job_id))
      return()
    }
    if (submit_script(state$script_path, state$run_dir,
                      stdout_pattern = state$resume_stdout_pattern,
                      stderr_pattern = state$resume_stderr_pattern)) {
      select_main_tab(if (isTRUE(caption_preferences$enabled)) "Plot dashboard" else "Job")
    }
  })

  observeEvent(input$resume_from_script, {
    tryCatch({
      if (!is.null(state$submit_process)) stop("Wait for the current SLURM submission to finish before preparing another resume.")
      original_path <- normalizePath(path.expand(input$resume_script_path), mustWork = TRUE)
      parsed <- parse_generated_script(original_path)
      if (!dir.exists(file.path(parsed$run_dir, ".nextflow")) || !dir.exists(file.path(parsed$run_dir, "work"))) {
        stop("The script's run directory must contain both .nextflow/ and work/. Select a script from the original run directory and preserve its cache files.")
      }
      if (!identical(parsed$profile, "peak_calling_analysis")) {
        stop("The script does not use the peak_calling_analysis profile.")
      }
      resume_account <- trimws(input$resume_slurm_account %||% "")
      resume_driver_partition <- trimws(input$resume_driver_partition %||% "")
      resume_task_partition <- trimws(input$resume_task_partition %||% "")
      if (nzchar(resume_account) && !grepl("^[A-Za-z0-9_.-]+$", resume_account)) {
        stop("SLURM account contains unsupported characters.")
      }
      if (nzchar(resume_driver_partition) && !grepl("^[A-Za-z0-9_.-]+$", resume_driver_partition)) {
        stop("SBATCH driver partition contains unsupported characters.")
      }
      if (nzchar(resume_task_partition) && !grepl("^[A-Za-z0-9_.-]+$", resume_task_partition)) {
        stop("Nextflow task partition contains unsupported characters.")
      }
      bam_plan <- prepare_bam_rename_plan(
        isTRUE(input$resume_normalize_bams),
        input$resume_experimental_bam_manifest,
        input$resume_comparison_bam_manifest
      )
      command_tokens <- parsed$command_tokens
      resume_params <- parsed$params

      if (nzchar(resume_account)) {
        command_tokens <- replace_command_parameter(command_tokens, "hpc_account", paste("-A", resume_account))
        resume_params$hpc_account <- paste("-A", resume_account)
      }
      if (nzchar(resume_task_partition)) {
        command_tokens <- replace_command_parameter(command_tokens, "hpc_partition", resume_task_partition)
        resume_params$hpc_partition <- resume_task_partition
      }

      extra_control_bams <- split_bam_patterns(input$resume_extra_rna_control_bams)
      if (length(extra_control_bams)) {
        merged_control_bams <- merge_bam_patterns(
          parsed$params$rna_control_bam_additional,
          input$resume_extra_rna_control_bams
        )
        command_tokens <- replace_command_parameter(command_tokens, "rna_control_bam_additional", merged_control_bams)
        resume_params$rna_control_bam_additional <- merged_control_bams
      }

      extra_treatment_bams <- split_bam_patterns(input$resume_extra_rna_treatment_bams)
      if (length(extra_treatment_bams)) {
        merged_treatment_bams <- merge_bam_patterns(
          parsed$params$rna_treatment_bam_additional,
          input$resume_extra_rna_treatment_bams
        )
        command_tokens <- replace_command_parameter(command_tokens, "rna_treatment_bam_additional", merged_treatment_bams)
        resume_params$rna_treatment_bam_additional <- merged_treatment_bams
      }

      if (length(bam_plan$experimental)) {
        normalized_pattern <- "renamed_bams/experimental/*{bam,bam.bai}"
        merged_patterns <- merge_bam_patterns(parsed$params$control_bams_additional, normalized_pattern)
        command_tokens <- replace_command_parameter(command_tokens, "control_bams_additional", merged_patterns)
        resume_params$control_bams_additional <- merged_patterns
      }
      if (length(bam_plan$comparison)) {
        normalized_pattern <- "renamed_bams/comparison/*{bam,bam.bai}"
        merged_patterns <- merge_bam_patterns(parsed$params$wt_bams_additional, normalized_pattern)
        command_tokens <- replace_command_parameter(command_tokens, "wt_bams_additional", merged_patterns)
        resume_params$wt_bams_additional <- merged_patterns
      }

      command_lines <- make_resume_command(command_tokens)
      resume_prefix <- if (parsed$command_first > 1L) parsed$lines[seq_len(parsed$command_first - 1L)] else character()
      if (nzchar(resume_account)) {
        resume_prefix <- replace_sbatch_directive(resume_prefix, "account", resume_account)
      }
      if (nzchar(resume_driver_partition)) {
        resume_prefix <- replace_sbatch_directive(resume_prefix, "partition", resume_driver_partition)
      }
      new_script_lines <- c(
        resume_prefix,
        bam_rename_script_lines(bam_plan),
        command_lines,
        if (parsed$command_last < length(parsed$lines)) parsed$lines[seq.int(parsed$command_last + 1L, length(parsed$lines))]
      )
      resume_path <- file.path(parsed$run_dir, "submit_pipeline_resume.sh")
      writeLines(new_script_lines, resume_path, useBytes = TRUE)
      Sys.chmod(resume_path, mode = "0750")

      populate_form_from_script(parsed)
      updateTextInput(session, "resume_slurm_account", value = "")
      updateTextInput(session, "resume_driver_partition", value = "")
      updateTextInput(session, "resume_task_partition", value = "")
      updateTextAreaInput(session, "resume_extra_rna_control_bams", value = "")
      updateTextAreaInput(session, "resume_extra_rna_treatment_bams", value = "")
      state$run_dir <- parsed$run_dir
      state$run_params <- resume_params
      state$pipeline_path <- parsed$pipeline
      state$script_path <- resume_path
      state$script <- paste(new_script_lines, collapse = "\n")
      state$job_id <- NULL
      state$output_log <- NULL
      state$error_log <- NULL
      state$resume_stdout_pattern <- parsed$slurm_output
      state$resume_stderr_pattern <- parsed$slurm_error
      state$files <- list()
      state$ready_outputs <- character()
      state$detected_plots <- character()
      state$plot_directories <- character()
      state$plot_states <- list()
      state$ready_plots <- character()
      state$captions <- list()
      state$caption_queue <- character()
      state$caption_jobs <- list()
      state$caption_task_keys <- list()
      state$caption_enqueued_at <- list()
      state$file_observations <- list()
      state$activity <- "Resume script prepared; waiting for submission."
      state$status <- "Resume script is ready to review and submit"
      state$info <- paste("Original script:", original_path, "\nResume script:", resume_path,
                          "\nRun folder:", parsed$run_dir)
      old_prefix <- state$resource_prefix
      if (!is.null(old_prefix)) try(shiny::removeResourcePath(old_prefix), silent = TRUE)
      prefix <- paste0("runfiles_", gsub("[^A-Za-z0-9]", "", session$token))
      state$resource_prefix <- prefix
      shiny::addResourcePath(prefix, parsed$run_dir)
      refresh_run_outputs(captions_enabled = isTRUE(caption_preferences$enabled))
      select_main_tab("Generated script")
      showNotification("Resume script prepared. Review it, then click Run generated script with SLURM.", type = "message")
    }, error = function(e) notify_error(conditionMessage(e)))
  })

  observeEvent(input$retry_captions, {
    if (is.null(state$run_dir) || !length(state$ready_plots)) return()
    for (plot_file in state$ready_plots) {
      paths <- caption_paths(plot_file)
      if (file.exists(paths$error)) unlink(paths$error)
      if (identical(state$captions[[plot_file]]$status, "error")) {
        state$captions[[plot_file]] <- list(status = "waiting", text = "")
      }
    }
    queue_missing_captions(state$ready_plots, enabled = isTRUE(caption_preferences$enabled))
    service_caption_jobs()
  })

  observeEvent(input$ai_plot_captions, {
    # Let users enable captions at any point: existing plots are scanned and
    # queued immediately; plots published later are picked up by the poller.
    caption_preferences$enabled <- isTRUE(input$ai_plot_captions)
    if (isTRUE(caption_preferences$enabled) && !is.null(state$run_dir)) {
      refresh_run_outputs(captions_enabled = TRUE)
      tryCatch(service_caption_jobs(), error = function(e) {
        state$caption_service_error <- conditionMessage(e)
      })
    }
  }, ignoreInit = TRUE)

  observe({
    invalidateLater(2000, session)
    if (is.null(state$run_dir) || !dir.exists(state$run_dir)) return()

    tryCatch(poll_submit_process(), error = function(e) {
      state$submit_process <- NULL
      state$submit_metadata <- NULL
      notify_error(paste("Could not read the sbatch response:", conditionMessage(e)))
    })

    if (!is.null(state$job_id)) {
      state$activity <- read_nextflow_activity(state$output_log)
      queue <- tryCatch(
        processx::run(
          "squeue", args = c("-h", "-j", state$job_id, "-o", "%T"),
          error_on_status = FALSE, timeout = 5000
        ),
        error = function(e) NULL
      )
      queue_state <- if (!is.null(queue) && queue$status == 0) trimws(queue$stdout) else ""
      if (nzchar(queue_state)) {
        state$status <- paste("SLURM:", queue_state)
      } else if (state$status != "Completed" && state$status != "Failed") {
        account <- tryCatch(
          processx::run(
            "sacct", args = c("-n", "-X", "-j", state$job_id, "--format=State"),
            error_on_status = FALSE, timeout = 5000
          ),
          error = function(e) NULL
        )
        account_state <- if (!is.null(account) && account$status == 0) trimws(account$stdout) else ""
        if (grepl("COMPLETED", account_state, fixed = TRUE)) {
          state$status <- "Completed"
        } else if (grepl("FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY", account_state)) {
          state$status <- paste("Failed:", trimws(account_state))
        } else if (is.null(queue) || queue$status != 0) {
          state$status <- "SLURM status commands unavailable on this host"
        }
      }
    }

    refresh_run_outputs(captions_enabled = isTRUE(caption_preferences$enabled))
    tryCatch({
      service_caption_jobs()
      state$caption_service_error <- ""
    }, error = function(e) {
      # Captioning is optional and must never interrupt the pipeline output
      # refresh or SLURM/Nextflow status updates.
      state$caption_service_error <- conditionMessage(e)
    })
  })

  tail_text <- function(path, label, n = 80L) {
    if (is.null(path) || !nzchar(path)) return(paste(label, "path is not set."))
    if (!file.exists(path)) return(paste("Waiting for", label, "file:", path))
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
    if (!length(lines)) return(paste(label, "file exists but has no output yet:", path))
    paste(tail(lines, n), collapse = "\n")
  }

  output$submit_button_ui <- renderUI({
    if (!is.null(state$submit_process)) {
      return(p(class = "subtle", "Submitting to SLURM… waiting for sbatch to return the job ID."))
    }
    if (is.null(state$script_path) || !is.null(state$job_id)) return(NULL)
    actionButton("submit", "Run generated script with SLURM", class = "btn-success", icon = icon("play"))
  })

  output$status <- renderText(state$status)
  output$job_info <- renderText(state$info)
  output$process_activity <- renderText(state$activity)
  output$scheduler_tools <- renderText({
    commands <- Sys.which(c("sbatch", "squeue", "sacct"))
    paste(names(commands), ifelse(nzchar(commands), commands, "not found in this R session's PATH"), sep = ": ", collapse = "\n")
  })
  output$script_preview <- renderText(state$script)
  output$pipeline_log <- renderText({
    req(state$run_dir)
    chunks <- c(
      paste0("SLURM stdout (", state$output_log, "):\n", tail_text(state$output_log, "SLURM stdout")),
      paste0("SLURM stderr (", state$error_log, "):\n", tail_text(state$error_log, "SLURM stderr")),
      paste0("Nextflow log (", file.path(state$run_dir, ".nextflow.log"), "):\n",
             tail_text(file.path(state$run_dir, ".nextflow.log"), "Nextflow log", 120L))
    )
    paste(chunks, collapse = "\n\n")
  })

  readme_pipeline_root <- function() {
    pipeline_file <- state$pipeline_path
    if (is.null(pipeline_file) || !nzchar(pipeline_file) || !file.exists(pipeline_file)) {
      pipeline_file <- input$pipeline_path
    }
    if (is.null(pipeline_file) || !nzchar(pipeline_file)) pipeline_file <- pipeline_default
    dirname(normalizePath(path.expand(pipeline_file), mustWork = FALSE))
  }

  render_readme_file <- function(paths, description) {
    existing <- paths[file.exists(paths) & !dir.exists(paths)]
    if (!length(existing)) {
      return(p(class = "subtle", paste(description, "could not be found in this pipeline checkout.")))
    }
    includeMarkdown(normalizePath(existing[[1]], mustWork = TRUE))
  }

  output$pipeline_readme_content <- renderUI({
    pipeline_root <- readme_pipeline_root()
    render_readme_file(
      c(file.path(pipeline_root, "README.md"),
        file.path(dirname(app_dir), "README.md")),
      "The pipeline README"
    )
  })

  output$shiny_readme_content <- renderUI({
    pipeline_root <- readme_pipeline_root()
    render_readme_file(
      c(file.path(pipeline_root, "shiny_gui", "README.md"),
        file.path(app_dir, "README.md"),
        file.path(dirname(app_dir), "shiny_gui", "README.md")),
      "The Shiny app README"
    )
  })


  # Update the iframe only when its file changes, preserving report interactions
  # during ordinary polling. Changing runs also changes this descriptor.
  report_state <- reactiveVal(list(status = "no_run"))
  observe({
    invalidateLater(3000, session)
    report <- latest_nextflow_report(state$run_dir)
    report$prefix <- state$resource_prefix
    if (!identical(report, isolate(report_state()))) report_state(report)
  })

  output$nextflow_report_content <- renderUI({
    report <- report_state()
    if (report$status == "no_run") {
      return(p(class = "subtle", "Generate a new run script or load a resume script to view that run's Nextflow report."))
    }
    if (report$status == "missing") {
      return(tagList(
        p(class = "subtle", "No Nextflow execution report has been found in this run folder yet. Nextflow normally writes it when the run finishes; this tab checks automatically every 3 seconds."),
        code(report$run_dir)))
    }
    if (report$status == "writing" || is.null(report$prefix)) {
      return(p(class = "subtle", paste("Report file found:", report$name,
        "— waiting for a complete HTML document before displaying it.")))
    }
    url <- paste0(resource_url(report$prefix, report$name), "?v=",
                  utils::URLencode(report$version, reserved = TRUE))
    tagList(
      p(strong(report$name), " — last modified: ", report$modified),
      p(class = "subtle", "Showing the newest report saved for this run. On resume, the previous report remains available until Nextflow replaces it."),
      p(tags$a("Open report in a separate browser tab", href = url, target = "_blank", rel = "noopener")),
      # Serve the original document so its JavaScript, navigation and charts work.
      # Relative URL also works behind RStudio/OnDemand and SSH tunnel proxies.
      tags$iframe(src = url, title = "Nextflow execution report",
                  style = "width: 100%; height: 85vh; min-height: 650px; border: 0; background: white;")
    )
  })

  output$caption_setup_status <- renderUI({
    if (nzchar(state$caption_service_error)) {
      return(p(class = "subtle", paste("Caption worker issue:", state$caption_service_error,
                                        "Pipeline output monitoring is still active.")))
    }
    if (!isTRUE(input$ai_plot_captions)) {
      return(p(class = "subtle", "AI captions are off. Existing saved captions remain visible."))
    }
    if (!nzchar(Sys.getenv("NEXPCP_OPENAI_API_KEY", unset = ""))) {
      return(p(class = "subtle", "AI captions are enabled in the interface, but NEXPCP_OPENAI_API_KEY is not set in this R session. Set it before starting the app, then restart RStudio/Shiny."))
    }
    model <- Sys.getenv("NEXPCP_CAPTION_MODEL", unset = "gpt-6-astra")
    p(class = "subtle", paste("AI captioning is enabled with model", model,
                               ". Captions are limited to heatmaps/ and nextflow_R_script_outputs/; up to four requests run at once, with as many as eight plots from one Nextflow task grouped per request."))
  })

  output$run_outputs <- renderUI({
    req(state$run_dir)
    files <- state$ready_outputs
    if (!length(files)) {
      return(div(class = "subtle", "Published run files will appear here as soon as they are created. Nextflow work and cache internals are excluded."))
    }
    prefix <- state$resource_prefix
    rows <- lapply(sort(files), function(file) {
      rel <- substring(file, nchar(state$run_dir) + 2L)
      url <- resource_url(prefix, rel)
      tags$li(tags$a(basename(file), href = url, download = basename(file), target = "_blank", rel = "noopener"),
              " — ", code(rel))
    })
    tagList(p(paste(length(files), "published run files available. Select a filename to open or download it.")),
            tags$ul(rows))
  })

  output$plot_gallery <- renderUI({
    req(state$run_dir)
    directories <- state$plot_directories
    if (!length(directories)) {
      return(div(class = "subtle", "The app is checking this run folder every 2 seconds. No PNG or PDF plot has been detected yet; a plot card will appear as soon as a plot file is found."))
    }
    selected_directory <- isolate(input$plot_directory_tabs)
    if (is.null(selected_directory) || !selected_directory %in% directories) {
      plot_times <- file.info(state$detected_plots)$mtime
      newest_index <- suppressWarnings(which.max(plot_times))
      if (length(newest_index)) {
        newest_plot <- state$detected_plots[[newest_index]]
        newest_relative <- substring(newest_plot, nchar(state$run_dir) + 2L)
        selected_directory <- dirname(newest_relative)
      } else {
        selected_directory <- directories[[1L]]
      }
    }
    tabs <- lapply(directories, function(relative_dir) {
      output_id <- get(relative_dir, envir = plot_directory_outputs, inherits = FALSE)
      tabPanel(
        title = if (identical(relative_dir, ".")) "Run root" else relative_dir,
        value = relative_dir,
        uiOutput(output_id)
      )
    })
    do.call(tabsetPanel, c(
      list(id = "plot_directory_tabs", type = "tabs", selected = selected_directory),
      tabs
    ))
  })

  observeEvent(input$plot_directory_tabs, {
    # Poll immediately when a directory is selected so newly published or
    # replaced files in that tab appear without waiting for the next timer.
    refresh_run_outputs(captions_enabled = isTRUE(caption_preferences$enabled))
  }, ignoreInit = TRUE)
}

app <- shinyApp(ui, server)
