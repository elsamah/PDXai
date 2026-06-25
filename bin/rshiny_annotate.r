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
  
  # -- Reactive state ----------------------------------------------------------
  
  # Results data frame persisted across samples during the session
  results <- reactiveVal(
    data.frame(
      dataset  = character(),
      sampleid = character(),
      stringsAsFactors = FALSE
    )
  )
  
  # Track which sample index we're on per dataset (for this session)
  sample_order <- reactiveVal(list())
  
  # Current sample reactive
  current_sample <- reactiveVal(NULL)
  
  # -- Initialise / reset sample queue when dataset changes -------------------
  observeEvent(input$dataset, {
    dataset   <- input$dataset
    all_ids   <- names(dfps[[dataset]])
    
    order_list           <- sample_order()
    order_list[[dataset]] <- sample(all_ids)   # random permutation
    sample_order(order_list)
    
    advance_to_next(dataset, order_list[[dataset]], position = 1L)
  }, ignoreNULL = TRUE)
  
  # Helper: pick the next un-annotated sample ----------------------------------
  advance_to_next <- function(dataset, shuffled_ids, position = NULL) {
    df <- results()
    
    if (is.null(position)) {
      # Find how many times each sample has been annotated
      done <- df[df$dataset == dataset, "sampleid"]
      remaining <- setdiff(shuffled_ids, done)
      if (length(remaining) == 0) remaining <- shuffled_ids  # all done: loop
      current_sample(list(dataset = dataset, sampleid = remaining[1]))
    } else {
      current_sample(list(dataset = dataset, sampleid = shuffled_ids[position]))
    }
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
    dataset     <- cs$dataset
    shuffled    <- sample_order()[[dataset]]
    advance_to_next(dataset, shuffled)
  })
  
  # -- Skip (no annotation saved) ----------------------------------------------
  observeEvent(input$btn_skip, {
    cs <- current_sample()
    req(cs)
    dataset  <- cs$dataset
    shuffled <- sample_order()[[dataset]]
    # Move current sample to the end of the queue so it comes back later
    current  <- cs$sampleid
    new_order <- c(setdiff(shuffled, current), current)
    ol <- sample_order()
    ol[[dataset]] <- new_order
    sample_order(ol)
    advance_to_next(dataset, new_order)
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
