#----------------
#### plotPDX ####
library(Xeva)
library(tidyverse)
library(shiny)
library(bslib)
library(patchwork)


####################
#### Parameters ####
source("~/git/PDXai/code/visualization.r")
time_unified <- seq(0, 60, by=2)
## Checks to make sure the control and treatment arm both have at least
# these many timepoint measurements
min_timepoints <- 2

# Organize dataset train/test/external
train_ds_i <- 'balanced'
test_ds_i <- 'paclitaxel_byl719'
predict_ds_i <- 'cfi945'

pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
outdir <- file.path(pdir, 'results')
#-----------------------------------------####
#---           RShiny ANNOTATE            ----
dfps <- readRDS(file=file.path("~/git/PDXai/data", "dfps.rds"))

read.table(file="~/git/PDXai/ref/balanced_training_ids_3.csv",
                            sep=",", header=T) %>%
  dplyr::mutate(UID=paste0(drug, ".", patient_id), 
                dataset='balanced') %>%
  dplyr::select(dataset, UID, Response) %>%
  magrittr::set_colnames(., c('dataset', 'sampleid', 'x1')) %>%
  write.table(., file="~/Desktop/balanced_training_ids_3.csv", sep=",",
              quote=F, col.names = T, row.names = F)
library(shiny)
library(bslib)
library(dplyr)
library(patchwork)

# =============================================================================
# ASSUMES these are available in the environment:
#   dfps          — the nested list described
#   ggPlotDrugCurve() — your plotting function
#   time_unified  — the time vector passed to ggPlotDrugCurve
# =============================================================================

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- page_sidebar(
  title = "Drug Response Annotator",
  theme = bs_theme(
    bootswatch  = "flatly",
    base_font   = font_google("Inter"),
    heading_font = font_google("Inter"),
    primary     = "#2C6FAC"
  ),
  
  # -- Sidebar -----------------------------------------------------------------
  sidebar = sidebar(
    width = 280,
    
    # Resume from CSV
    card(
      card_header("Resume Session"),
      fileInput(
        inputId     = "file_resume",
        label       = NULL,
        accept      = ".csv",
        placeholder = "Upload annotation CSV…",
        buttonLabel = "Browse"
      ),
      uiOutput("resume_status")
    ),
    
    hr(),
    
    # Dataset selector
    selectInput(
      inputId  = "dataset",
      label    = "Dataset",
      choices  = names(dfps),
      selected = names(dfps)[1]
    ),
    
    # Sample info (populated reactively)
    card(
      card_header("Current Sample"),
      verbatimTextOutput("current_sample_text", placeholder = TRUE)
    ),
    
    hr(),
    
    # Annotation controls
    h6("Annotation", class = "text-muted text-uppercase fw-bold"),
    
    radioButtons(
      inputId  = "response",
      label    = "Response",
      choices  = c("CR", "PR", "SD", "PD"),
      inline   = TRUE
    ),
    
    radioButtons(
      inputId  = "resistance",
      label    = "Acquired Resistance",
      choices  = c("+" = "+", "−" = "-"),
      inline   = TRUE
    ),
    
    # Action buttons
    div(
      style = "display: flex; gap: 8px; margin-top: 4px;",
      actionButton("btn_save", "Save & Next",
                   class = "btn-primary", style = "flex: 1;"),
      actionButton("btn_skip", "Skip",
                   class = "btn-outline-secondary", style = "flex: 1;")
    ),
    
    hr(),
    
    # Export
    downloadButton("btn_export", "Export CSV", class = "btn-outline-primary w-100"),
    
    hr(),
    
    # Progress summary
    card(
      card_header("Session Progress"),
      tableOutput("progress_table")
    )
  ),
  
  # -- Main panel --------------------------------------------------------------
  layout_columns(
    col_widths = 12,
    
    card(
      card_header(textOutput("plot_title")),
      plotOutput("drug_plot", height = "500px"),
      card_footer(
        span(class = "text-muted small",
             "Left: Volume change (VC) with thresholds  |  Right: Raw volume")
      )
    )
  )
)

# -----------------------------------------------------------------------------
# SERVER
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  `%||%` <- function(a, b) if (!is.null(a)) a else b
  
  # -- Reactive state ----------------------------------------------------------
  
  # Results data frame persisted across samples during the session
  results <- reactiveVal(
    data.frame(
      dataset  = character(),
      sampleid = character(),
      stringsAsFactors = FALSE
    )
  )
  
  # Ordered queue of sample IDs per dataset
  sample_order <- reactiveVal(list())
  
  # Current position index (1-based) within each dataset's queue
  queue_pos <- reactiveVal(list())
  
  # Current sample reactive
  current_sample <- reactiveVal(NULL)
  
  # -- Load existing CSV to resume session ------------------------------------
  observeEvent(input$file_resume, {
    req(input$file_resume)
    tryCatch({
      uploaded <- read.csv(input$file_resume$datapath,
                           stringsAsFactors = FALSE,
                           na.strings       = c("", "NA"))
      
      # Validate expected columns
      if (!all(c("dataset", "sampleid") %in% names(uploaded))) {
        showNotification(
          "CSV must contain 'dataset' and 'sampleid' columns.",
          type = "error", duration = 6
        )
        return()
      }
      
      # Validate datasets exist in dfps
      unknown <- setdiff(unique(uploaded$dataset), names(dfps))
      if (length(unknown) > 0) {
        showNotification(
          paste0("Unknown dataset(s) in CSV: ", paste(unknown, collapse = ", ")),
          type = "warning", duration = 8
        )
      }
      
      results(uploaded)
      
      # Build a fresh random queue for the current dataset and start at position 1.
      # Since we allow multiple annotation passes, we don't skip already-annotated
      # samples — we just randomise the order and begin from the top.
      dataset   <- input$dataset
      all_ids   <- names(dfps[[dataset]])
      new_order <- sample(all_ids)
      
      ol <- sample_order()
      ol[[dataset]] <- new_order
      sample_order(ol)
      
      pos <- queue_pos()
      pos[[dataset]] <- 1L
      queue_pos(pos)
      
      current_sample(list(dataset = dataset, sampleid = new_order[1]))
      
      n_rows <- nrow(uploaded)
      showNotification(
        paste0("Resumed: ", n_rows, " existing annotation row(s) loaded."),
        type = "message", duration = 5
      )
    }, error = function(e) {
      showNotification(
        paste0("Failed to load CSV: ", conditionMessage(e)),
        type = "error", duration = 8
      )
    })
  })
  
  # Status message under the file input
  output$resume_status <- renderUI({
    df <- results()
    if (nrow(df) == 0) {
      tags$small(class = "text-muted", "No session loaded — starting fresh.")
    } else {
      tags$small(class = "text-success",
                 icon("circle-check"),
                 paste0(" ", nrow(df), " row(s) loaded."))
    }
  })
  
  
  observeEvent(input$dataset, {
    dataset <- input$dataset
    ol      <- sample_order()
    
    # Build a new queue only if one doesn't exist (e.g. upload already set one)
    if (is.null(ol[[dataset]])) {
      new_order         <- sample(names(dfps[[dataset]]))
      ol[[dataset]]     <- new_order
      sample_order(ol)
      
      pos <- queue_pos()
      pos[[dataset]] <- 1L
      queue_pos(pos)
    }
    
    # Jump to the current position for this dataset (default 1)
    pos   <- queue_pos()
    idx   <- pos[[dataset]] %||% 1L
    queue <- ol[[dataset]]
    current_sample(list(dataset = dataset, sampleid = queue[idx]))
  }, ignoreNULL = TRUE)
  
  # Helper: advance the position counter and update current_sample -------------
  advance_to_next <- function(dataset) {
    ol    <- sample_order()
    queue <- ol[[dataset]]
    
    pos <- queue_pos()
    idx <- (pos[[dataset]] %||% 1L) + 1L
    
    # Wrap around and reshuffle when we reach the end of the queue
    if (idx > length(queue)) {
      queue         <- sample(queue)
      ol[[dataset]] <- queue
      sample_order(ol)
      idx <- 1L
    }
    
    pos[[dataset]] <- idx
    queue_pos(pos)
    
    current_sample(list(dataset = dataset, sampleid = queue[idx]))
  }
  
  # -- Plot title --------------------------------------------------------------
  output$plot_title <- renderText({
    cs <- current_sample()
    req(cs)
    paste0(cs$dataset, "  —  ", cs$sampleid)
  })
  
  # -- Current sample text -----------------------------------------------------
  output$current_sample_text <- renderText({
    cs <- current_sample()
    req(cs)
    df <- results()
    n_annotations <- nrow(df[df$dataset == cs$dataset &
                               df$sampleid == cs$sampleid, ])
    paste0(cs$sampleid,
           "\nAnnotations so far: ", n_annotations)
  })
  
  # -- Drug curve plot ---------------------------------------------------------
  output$drug_plot <- renderPlot({
    cs <- current_sample()
    req(cs)
    
    p1 <- ggPlotDrugCurve(
      obj          = dfps,
      dataset      = cs$dataset,
      sampleid     = cs$sampleid,
      time_unified = time_unified,
      plot.type    = "vc",
      thresholds   = c(30, -30, -70)
    )
    p2 <- ggPlotDrugCurve(
      obj          = dfps,
      dataset      = cs$dataset,
      sampleid     = cs$sampleid,
      time_unified = time_unified,
      plot.type    = "volume"
    )
    p1 + p2
  })
  
  # -- Save annotation & advance -----------------------------------------------
  observeEvent(input$btn_save, {
    cs  <- current_sample()
    req(cs)
    
    label <- paste0(input$response, input$resistance)   # e.g. "CR+"
    
    df  <- results()
    
    # Find or create the row for this dataset+sample
    row_idx <- which(df$dataset == cs$dataset & df$sampleid == cs$sampleid)
    
    if (length(row_idx) == 0) {
      # New row — first annotation
      new_row <- data.frame(dataset  = cs$dataset,
                            sampleid = cs$sampleid,
                            x1       = label,
                            stringsAsFactors = FALSE)
      df <- dplyr::bind_rows(df, new_row)
    } else {
      # Existing row — find the next empty xN column
      row     <- df[row_idx, , drop = FALSE]
      x_cols  <- grep("^x\\d+$", names(df), value = TRUE)
      filled  <- sapply(x_cols, function(col) !is.na(row[[col]]))
      next_col <- x_cols[!filled][1]
      
      if (is.na(next_col)) {
        # All existing xN columns filled — add a new one
        next_col <- paste0("x", length(x_cols) + 1)
        df[[next_col]] <- NA_character_
      }
      df[row_idx, next_col] <- label
    }
    
    results(df)
    
    # Advance to next sample
    advance_to_next(cs$dataset)
  })
  
  # -- Skip (no annotation saved) ----------------------------------------------
  observeEvent(input$btn_skip, {
    cs <- current_sample()
    req(cs)
    dataset <- cs$dataset
    ol      <- sample_order()
    queue   <- ol[[dataset]]
    pos     <- queue_pos()
    idx     <- pos[[dataset]] %||% 1L
    
    # Remove current sample from its position and append to end of queue
    current   <- cs$sampleid
    new_queue <- c(queue[-idx], current)
    ol[[dataset]] <- new_queue
    sample_order(ol)
    
    # Don't increment idx — the next sample has slid into this position
    next_idx <- min(idx, length(new_queue))
    pos[[dataset]] <- next_idx
    queue_pos(pos)
    
    current_sample(list(dataset = dataset, sampleid = new_queue[next_idx]))
  })
  
  # -- Progress table ----------------------------------------------------------
  output$progress_table <- renderTable({
    df <- results()
    if (nrow(df) == 0) return(data.frame(Dataset = character(),
                                         Annotated = integer()))
    df %>%
      group_by(Dataset = dataset) %>%
      summarise(Annotated = n(), .groups = "drop")
  }, striped = TRUE, hover = TRUE, small = TRUE)
  
  # -- CSV export --------------------------------------------------------------
  output$btn_export <- downloadHandler(
    filename = function() {
      paste0("drug_annotations_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      write.csv(results(), file, row.names = FALSE, na = "")
    }
  )
}

# -----------------------------------------------------------------------------
shinyApp(ui, server)
