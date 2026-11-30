#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: caption_worker.R request.json first-caption.txt")
`%||%` <- function(x, y) if (is.null(x)) y else x

request_path <- args[[1]]
legacy_caption_path <- args[[2]]
request_data <- NULL
plots <- list()
temporary_images <- character()

safe_context_text <- function(x) {
  x <- paste(x, collapse = "\n")
  gsub("/[^[:space:]\\\"';,]+", "[absolute path]", x, perl = TRUE)
}

write_errors <- function(message) {
  for (plot in plots) {
    error_path <- plot$error_path %||% paste0(plot$caption_path, ".error")
    if (!is.null(error_path) && nzchar(error_path)) {
      try(writeLines(message, error_path, useBytes = TRUE), silent = TRUE)
    }
  }
}

# Keep the API's diagnostic fields instead of httr2's generic HTTP status.
# Never include the request body, Authorization header, or image data in errors.
redact_caption_error <- function(message) {
  key <- Sys.getenv("NEXPCP_OPENAI_API_KEY", unset = "")
  if (nzchar(key)) message <- gsub(key, "[API key redacted]", message, fixed = TRUE)
  substr(message, 1L, 8000L)
}

caption_api_error <- function(response, model) {
  payload <- tryCatch(httr2::resp_body_json(response, simplifyVector = FALSE),
                      error = function(e) NULL)
  api_error <- if (is.list(payload) && is.list(payload$error)) payload$error else list()
  scalar <- function(x) {
    if (is.null(x) || !is.atomic(x) || length(x) != 1L || is.na(x)) return("")
    trimws(as.character(x))
  }
  details <- c(paste0("OpenAI caption request failed (HTTP ", httr2::resp_status(response),
                      "; model: ", model, ")."))
  explanation <- scalar(api_error$message)
  if (nzchar(explanation)) {
    details <- c(details, explanation)
  } else {
    details <- c(details, "The server did not return a readable OpenAI error message.")
  }
  for (field in c("type", "code", "param")) {
    value <- scalar(api_error[[field]])
    if (nzchar(value)) details <- c(details, paste0(field, ": ", value))
  }
  request_id <- scalar(httr2::resp_header(response, "x-request-id"))
  if (nzchar(request_id)) details <- c(details, paste0("Request ID: ", request_id))
  redact_caption_error(paste(details, collapse = "\n"))
}

find_task_context <- function(plot_path, run_dir) {
  work_root <- file.path(run_dir, "work")
  empty <- list(task_hash = "No exact output-name match was found in retained Nextflow work files.",
                command = character(), log = character(), inputs = character(), nextflow = character())
  if (!dir.exists(work_root)) return(empty)

  matching_outputs <- Sys.glob(file.path(work_root, "*", "*", basename(plot_path)))
  matches <- unique(dirname(matching_outputs))
  matches <- matches[file.exists(file.path(matches, ".command.sh"))]
  if (!length(matches)) return(empty)
  if (length(matches) > 1L) {
    published_md5 <- unname(tools::md5sum(plot_path))
    same <- vapply(matches, function(task_dir) {
      identical(unname(tools::md5sum(file.path(task_dir, basename(plot_path)))), published_md5)
    }, logical(1))
    if (any(same)) matches <- matches[same]
  }
  task_dir <- matches[[1]]
  task_hash <- basename(task_dir)
  task_inputs <- list.files(task_dir, full.names = FALSE, all.files = FALSE)
  task_inputs <- task_inputs[grepl("\\.(bam|bai|bigwig|bw|bed|broadpeak|narrowpeak|gtf|fai|tsv|csv|txt)$",
                                   task_inputs, ignore.case = TRUE)]
  nf_log <- file.path(run_dir, ".nextflow.log")
  matching_log <- character()
  if (file.exists(nf_log)) {
    log_lines <- tryCatch(system2("tail", args = c("-n", "5000", nf_log), stdout = TRUE, stderr = FALSE),
                          error = function(e) character())
    matching_log <- tail(grep(task_hash, log_lines, value = TRUE, fixed = TRUE), 12L)
  }
  list(task_hash = task_hash,
       command = if (file.exists(file.path(task_dir, ".command.sh")))
         head(readLines(file.path(task_dir, ".command.sh"), warn = FALSE), 100L) else character(),
       log = if (file.exists(file.path(task_dir, ".command.log")))
         tail(readLines(file.path(task_dir, ".command.log"), warn = FALSE), 30L) else character(),
       inputs = head(task_inputs, 50L), nextflow = matching_log)
}

tryCatch({
  suppressPackageStartupMessages({
    library(httr2)
    library(jsonlite)
  })
  request_data <- jsonlite::fromJSON(request_path, simplifyVector = FALSE)
  unlink(request_path)

  # Accept the old single-plot request shape so an already running app can
  # finish a worker that was launched just before an app restart.
  plots <- request_data$plots %||% list(list(
    id = "P1", plot_path = request_data$plot_path,
    caption_path = legacy_caption_path,
    error_path = paste0(legacy_caption_path, ".error"),
    filename = basename(request_data$plot_path)
  ))
  if (!length(plots)) stop("The caption request contains no plots.")
  api_key <- Sys.getenv("NEXPCP_OPENAI_API_KEY", unset = "")
  if (!nzchar(api_key)) stop("NEXPCP_OPENAI_API_KEY is not set in the Shiny R session.")

  run_dir <- request_data$run_dir %||% dirname(plots[[1]]$plot_path)
  normalized_run <- gsub("\\\\", "/", normalizePath(run_dir, mustWork = TRUE))
  for (plot in plots) {
    normalized_plot <- gsub("\\\\", "/", normalizePath(plot$plot_path, mustWork = TRUE))
    relative_plot <- substring(normalized_plot, nchar(normalized_run) + 2L)
    if (!grepl("^(heatmaps|nextflow_R_script_outputs)(/|$)", relative_plot)) {
      stop("AI captions are limited to plots under heatmaps/ and nextflow_R_script_outputs/.")
    }
  }

  task <- find_task_context(plots[[1]]$plot_path, run_dir)
  task_context <- paste(
    "Matching Nextflow task work directory hash:", task$task_hash,
    "Input/output file names in that task directory:", paste(task$inputs, collapse = ", "),
    "Nextflow log lines for the matching task:", safe_context_text(task$nextflow),
    "Actual rendered task command (.command.sh), paths redacted:", safe_context_text(task$command),
    "Task log excerpt:", safe_context_text(task$log), sep = "\n\n"
  )

  image_content <- list()
  image_ids <- character()
  for (i in seq_along(plots)) {
    plot <- plots[[i]]
    plot_path <- plot$plot_path
    image_path <- plot_path
    if (identical(tolower(tools::file_ext(plot_path)), "pdf")) {
      if (!requireNamespace("pdftools", quietly = TRUE)) {
        stop("The pdftools R package is required to create AI captions for PDF plots.")
      }
      image_path <- tempfile(fileext = ".png")
      pdftools::pdf_convert(plot_path, format = "png", pages = 1L, dpi = 110L,
                            filenames = image_path, verbose = FALSE)
      temporary_images <- c(temporary_images, image_path)
    }
    if (!file.exists(image_path)) stop(paste("Could not render plot image:", basename(plot_path)))
    image_raw <- readBin(image_path, what = "raw", n = file.info(image_path)$size)
    # base64_enc inserts line breaks; data URLs must be a single line.
    image_b64 <- gsub("[[:space:]]", "", jsonlite::base64_enc(image_raw))
    id <- plot$id %||% paste0("P", i)
    image_ids <- c(image_ids, id)
    image_content <- c(image_content,
      list(list(type = "input_text", text = paste0("Plot ", id, ": ", plot$filename %||% basename(plot_path)))),
      list(list(type = "input_image", image_url = paste0("data:image/png;base64,", image_b64), detail = "auto"))
    )
  }

  prompt <- paste(
    "Analyze this group of scientific plots. They were generated by the same Nextflow task,",
    "so use the shared run parameters and task provenance once for the whole group.",
    "Return only valid JSON in this exact form: {\"captions\":[{\"id\":\"P1\",\"caption\":\"...\"}]}. Include exactly one entry for each supplied plot ID.",
    "Write an individual 3–5 sentence caption for each image. Describe plot type, axes, groups,",
    "colors, panels, and the main visible pattern when discernible. Identify conditions, perturbations,",
    "assays, and comparisons only when supported by the run parameters, actual task command, task inputs,",
    "and pipeline log; state uncertainty when needed. Do not claim significance or causality unless shown.",
    "Use plain language suitable beneath a lab dashboard plot. Do not repeat machine paths or invent details.",
    "Shared run and Nextflow task context:\n", request_data$context, "\n\n", task_context
  )
  content <- c(list(list(type = "input_text", text = prompt)), image_content)
  model <- trimws(Sys.getenv("NEXPCP_CAPTION_MODEL", unset = "gpt-6-astra"))
  if (!nzchar(model)) stop("NEXPCP_CAPTION_MODEL is empty. Set it to an API model ID.")
  body <- list(model = model,
               max_output_tokens = min(3500L, max(500L, 350L * length(plots))),
               input = list(list(role = "user", content = content)))
  response <- httr2::request("https://api.openai.com/v1/responses") |>
    httr2::req_auth_bearer_token(api_key) |>
    httr2::req_body_json(body) |>
    httr2::req_timeout(120) |>
    # Inspect HTTP errors ourselves so the API message reaches the plot card.
    httr2::req_error(is_error = function(resp) FALSE) |>
    httr2::req_perform()
  if (httr2::resp_status(response) >= 400L) {
    stop(caption_api_error(response, model), call. = FALSE)
  }
  result <- httr2::resp_body_json(response, simplifyVector = FALSE)
  text_parts <- character()
  for (item in result$output %||% list()) {
    for (part in item$content %||% list()) {
      if (identical(part$type, "output_text") && nzchar(part$text %||% "")) text_parts <- c(text_parts, part$text)
    }
  }
  response_text <- trimws(paste(text_parts, collapse = "\n"))
  if (!nzchar(response_text)) stop("The model returned no caption text.")
  json_start <- regexpr("\\{", response_text)[[1]]
  json_ends <- gregexpr("\\}", response_text)[[1]]
  json_end <- if (json_ends[[1]] < 0) -1L else max(json_ends)
  if (json_start < 1L || json_end < json_start) stop("The model response was not valid caption JSON.")
  caption_data <- jsonlite::fromJSON(substr(response_text, json_start, json_end), simplifyVector = FALSE)
  captions <- caption_data$captions %||% list()
  caption_map <- setNames(vapply(captions, function(x) as.character(x$caption %||% ""), character(1)),
                          vapply(captions, function(x) as.character(x$id %||% ""), character(1)))
  for (i in seq_along(plots)) {
    plot <- plots[[i]]
    id <- image_ids[[i]]
    caption <- trimws(caption_map[[id]] %||% "")
    if (!nzchar(caption)) {
      writeLines(paste("The model omitted caption", id, "from its batch response."),
                 plot$error_path %||% paste0(plot$caption_path, ".error"), useBytes = TRUE)
      next
    }
    writeLines(caption, plot$caption_path, useBytes = TRUE)
    error_path <- plot$error_path %||% paste0(plot$caption_path, ".error")
    if (file.exists(error_path)) unlink(error_path)
  }
}, error = function(e) {
  unlink(request_path)
  error_message <- redact_caption_error(conditionMessage(e))
  write_errors(error_message)
  message(error_message)
  quit(save = "no", status = 1L)
}, finally = {
  if (length(temporary_images)) unlink(temporary_images)
})
