#' What a file in an assembly output folder is, from its name
#'
#' @param f file names
#' @noRd
assembly_file_kind <- function(f) {
  kinds <- c(
    "_all_contigs\\.fasta\\.gz$" = "All contigs",
    "_all_contigs_info\\.txt$" = "All contigs: settings used",
    "_assembly_\\d+\\.fasta$" = "Assembly",
    "_reads\\.tar\\.gz$" = "Reads archive",
    "_coverageStats\\.csv$" = "Coverage stats",
    "_coverage\\.csv$" = "Coverage",
    "_coverage\\.pdf$" = "Coverage plot",
    "\\.bam$" = "Read alignment",
    "^assembler\\.log\\.txt$" = "Assembler log",
    "_summary\\.txt$" = "Assembler summary",
    "^blast_genbank_" = "BLAST hits",
    "^NF_work_dir_" = "Work folder pointer"
  )
  out <- rep("", length(f))
  for (p in rev(names(kinds))) out[grepl(p, f)] <- kinds[[p]]
  out
}

#' Files of one sample's assembly output, one row per file
#'
#' @param dir_out project output folder
#' @param id sample ID
#'
#' @return data frame: folder (parameter set), file, kind, size, written, path
#' @noRd
assembly_files <- function(dir_out, id) {
  root <- file.path(dir_out, id, "assemble")
  f <- list.files(root, recursive = TRUE, full.names = FALSE)
  # one level only: reference folders and the like are reached through Open folder
  f <- f[lengths(strsplit(f, "/", fixed = TRUE)) == 2L]
  info <- file.info(file.path(root, f))
  d <- data.frame(
    folder = dirname(f), file = basename(f), kind = assembly_file_kind(basename(f)),
    size = info$size, written = format(info$mtime, "%Y-%m-%d %H:%M"),
    path = normalizePath(file.path(root, f), mustWork = FALSE)
  )
  d <- d[order(d$folder, d$kind == "", d$kind, d$file), , drop = FALSE]
  rownames(d) <- NULL
  d
}

assembly_file_size <- function(x) {
  ifelse(is.na(x), "", vapply(x, function(b) format(structure(b, class = "object_size"), units = "auto", standard = "SI"), ""))
}

#' "Files on disk" panel of a sample (UI)
#' @noRd
files_on_disk_ui <- function(id) {
  ns <- NS(id)
  tags$details(
    class = "mp-files-on-disk", style = "margin: 10px;",
    tags$summary(tags$b("Files on disk")),
    uiOutput(ns("panel"))
  )
}

#' "Files on disk" panel of a sample (server)
#'
#' @param id module id
#' @param sample reactive: the sample ID shown
#' @param hide reactive: parameter set folders not to list
#' @noRd
files_on_disk_server <- function(id, sample, hide = reactive(character(0))) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    dir_out <- function() session$userData$dir_out
    files <- reactive({
      d <- assembly_files(dir_out(), req(sample()))
      d[!d$folder %in% hide(), , drop = FALSE]
    })
    index <- function() file.path(dir_out(), "all_contigs_index.csv")
    copy_btn <- function(path, label = NULL) tags$button(
      type = "button", class = "btn btn-default btn-xs", title = "Copy the path",
      onclick = "navigator.clipboard.writeText(this.dataset.path)", `data-path` = path, mp_icon("copy"), label
    )

    output$panel <- renderUI({
      d <- files()
      if (!nrow(d)) return(p(class = "text-muted", "No assembly files on disk for this sample."))
      o <- DBI::dbGetQuery(session$userData$con, "SELECT assemble_opts, assembler FROM assemble_opts")
      root <- file.path(dir_out(), sample(), "assemble")
      tagList(
        p(class = "text-muted mp-help-text",
          "Files the assembly step saved for this sample. Tick files to download them. Files in subfolders are not listed; open the folder to see them."),
        lapply(unique(d$folder), function(s) {
          pth <- normalizePath(file.path(root, s), mustWork = FALSE)
          div(
            style = "margin-bottom: 4px;",
            tags$b(opts_shown(s, o$assembler[match(s, o$assemble_opts)])), " ",
            tags$code(style = "word-break: break-all;", pth), " ",
            copy_btn(pth),
            tags$button(
              type = "button", class = "btn btn-default btn-xs", title = "Open this folder",
              onclick = sprintf("Shiny.setInputValue('%s', this.dataset.path, {priority: 'event'})", ns("open")),
              `data-path` = pth, mp_icon("folder-open")
            )
          )
        }),
        reactable::reactableOutput(ns("table")),
        div(
          style = "margin-top: 6px;",
          downloadButton(ns("download"), "Download selected", class = "btn-default btn-sm")
        ),
        div(
          style = "margin-top: 10px;",
          tags$b("All kept contigs, every sample: "),
          if (file.exists(index())) {
            tagList(tags$code(style = "word-break: break-all;", normalizePath(index())), " ", copy_btn(normalizePath(index())),
                    downloadButton(ns("index"), "Download list", class = "btn-default btn-xs"))
          } else {
            span(class = "text-muted",
                 "a list (all_contigs_index.csv) is written to the output folder after a run with \"Keep all contigs\" on.")
          }
        )
      )
    })

    output$table <- reactable::renderReactable({
      d <- files()
      o <- DBI::dbGetQuery(session$userData$con, "SELECT assemble_opts, assembler FROM assemble_opts")
      d$folder <- opts_shown(d$folder, o$assembler[match(d$folder, o$assemble_opts)])
      d$size <- assembly_file_size(d$size)
      reactable::reactable(
        d[c("folder", "kind", "file", "size", "written")],
        compact = TRUE, sortable = FALSE, pagination = FALSE, selection = "multiple", onClick = "select",
        resizable = TRUE, height = min(400, 60 + 30 * nrow(d)),
        columns = list(
          folder = colDef(name = "Parameter set", minWidth = 130),
          kind = colDef(name = "What it is", minWidth = 140),
          file = colDef(name = "File", minWidth = 220),
          size = colDef(name = "Size", width = 90, align = "right"),
          written = colDef(name = "Written", width = 130)
        )
      )
    })

    observeEvent(input$open, open_path(input$open))

    picked <- reactive(files()$path[reactable::getReactableState("table", "selected")])
    output$download <- downloadHandler(
      filename = function() {
        p <- picked()
        if (length(p) == 1L) basename(p) else paste0(sample(), "_assembly_files.tar")
      },
      content = function(file) {
        p <- picked()
        if (!length(p)) {
          mp_toast("Tick one or more files first.", type = "warning")
          stop("no files selected")
        }
        if (length(p) == 1L) {
          file.copy(p, file, overwrite = TRUE)
        } else {
          root <- normalizePath(file.path(dir_out(), sample(), "assemble"))
          owd <- setwd(root)
          on.exit(setwd(owd))
          utils::tar(file, files = substring(p, nchar(root) + 2L), compression = "none",
                     tar = if (nzchar(Sys.which("tar"))) "tar" else "internal")
        }
      }
    )
    output$index <- downloadHandler(
      filename = "all_contigs_index.csv",
      content = function(file) file.copy(index(), file, overwrite = TRUE)
    )
  })
}
