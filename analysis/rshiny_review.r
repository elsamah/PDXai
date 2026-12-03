library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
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

read.table(file="~/git/PDXai/ref/balanced_training_ids_4.csv",
           sep=",", header=T) %>%
  dplyr::mutate(UID=paste0(drug, ".", patient_id), 
                dataset='balanced') %>%
  dplyr::select(dataset, UID, Response) %>%
  magrittr::set_colnames(., c('dataset', 'sampleid', 'x1')) %>%
  write.table(., file="~/Desktop/balanced_training_ids_3.csv", sep=",",
              quote=F, col.names = T, row.names = F)

ANNOTATION_CSV_DEFAULT <- "~/git/PDXai/ref/balanced_training_ids_5.csv"  # adjust as needed

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- page_sidebar(
  title = "Drug Curve Browser",
  theme = bs_theme(
    bootswatch   = "flatly",
    base_font    = font_google("Inter"),
    heading_font = font_google("Inter"),
    primary      = "#2C6FAC"
  ),
  
  sidebar = sidebar(
    width = 300,
    
    # Load annotation CSV
    card(
      card_header("Annotation File"),
      fileInput(
        inputId     = "file_ann",
        label       = NULL,
        accept      = ".csv",
        placeholder = "Upload annotation CSV…",
        buttonLabel = "Browse"
      ),
      uiOutput("file_status")
    ),
    
    hr(),
    
    # Column selector (x1, x2, x3...)
    selectInput(
      inputId = "filter_col",
      label   = "Annotation column",
      choices = NULL   # populated reactively
    ),
    
    # Value selector (PD-, PR+, etc.) — populated based on filter_col
    selectInput(
      inputId = "filter_val",
      label   = "Filter value",
      choices = NULL
    ),
    
    hr(),
    
    # Page navigation
    div(
      style = "display: flex; gap: 8px;",
      actionButton("btn_prev", "← Prev", class = "btn-outline-secondary", style = "flex: 1;"),
      actionButton("btn_next", "Next →", class = "btn-primary", style = "flex: 1;")
    ),
    
    div(style = "margin-top: 10px;",
        uiOutput("page_status")),
    
    hr(),
    
    card(
      card_header("Matches"),
      tableOutput("match_summary")
    )
  ),
  
  card(
    card_header(textOutput("grid_title")),
    plotOutput("plot_grid", height = "750px")
  )
)

# -----------------------------------------------------------------------------
# SERVER
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # -- Reactive annotation data -------------------------------------------------
  ann_data <- reactiveVal(NULL)
  
  # Load default file on startup if it exists
  observe({
    if (is.null(ann_data()) && file.exists(ANNOTATION_CSV_DEFAULT)) {
      df <- read.csv(ANNOTATION_CSV_DEFAULT, stringsAsFactors = FALSE)
      ann_data(df)
    }
  })
  
  # Load uploaded file
  observeEvent(input$file_ann, {
    req(input$file_ann)
    tryCatch({
      df <- read.csv(input$file_ann$datapath, stringsAsFactors = FALSE,
                     na.strings = c("", "NA"))
      if (!all(c("dataset", "sampleid") %in% names(df))) {
        showNotification("CSV must contain 'dataset' and 'sampleid' columns.",
                         type = "error", duration = 6)
        return()
      }
      ann_data(df)
      showNotification(paste0("Loaded ", nrow(df), " rows."),
                       type = "message", duration = 4)
    }, error = function(e) {
      showNotification(paste0("Failed to load CSV: ", conditionMessage(e)),
                       type = "error", duration = 8)
    })
  })
  
  output$file_status <- renderUI({
    df <- ann_data()
    if (is.null(df)) {
      tags$small(class = "text-muted", "No file loaded.")
    } else {
      tags$small(class = "text-success",
                 icon("circle-check"),
                 paste0(" ", nrow(df), " rows loaded."))
    }
  })
  
  # -- Populate annotation column choices (x1, x2, ...) ------------------------
  observeEvent(ann_data(), {
    df <- ann_data()
    req(df)
    x_cols <- grep("^x\\d+$", names(df), value = TRUE)
    updateSelectInput(session, "filter_col", choices = x_cols,
                      selected = if (length(x_cols) > 0) x_cols[1] else NULL)
  })
  
  # -- Populate filter value choices based on selected column ------------------
  observeEvent(input$filter_col, {
    df <- ann_data()
    req(df, input$filter_col)
    vals <- sort(unique(na.omit(df[[input$filter_col]])))
    updateSelectInput(session, "filter_val", choices = vals,
                      selected = if (length(vals) > 0) vals[1] else NULL)
  })
  
  # -- Filtered sample list ------------------------------------------------------
  filtered_samples <- reactive({
    df <- ann_data()
    req(df, input$filter_col, input$filter_val)
    df[df[[input$filter_col]] == input$filter_val & !is.na(df[[input$filter_col]]), ]
  })
  
  # Reset page to 1 whenever the filter changes
  current_page <- reactiveVal(1L)
  observeEvent(list(input$filter_col, input$filter_val), {
    current_page(1L)
  })
  
  n_per_page <- 4L
  
  total_pages <- reactive({
    n <- nrow(filtered_samples())
    max(1L, ceiling(n / n_per_page))
  })
  
  # -- Page navigation -----------------------------------------------------------
  observeEvent(input$btn_next, {
    current_page(min(current_page() + 1L, total_pages()))
  })
  
  observeEvent(input$btn_prev, {
    current_page(max(current_page() - 1L, 1L))
  })
  
  output$page_status <- renderUI({
    tags$div(
      style = "text-align: center; font-weight: 600;",
      paste0("Page ", current_page(), " of ", total_pages())
    )
  })
  
  output$match_summary <- renderTable({
    n <- nrow(filtered_samples())
    data.frame(
      Filter  = paste0(input$filter_col, " == ", input$filter_val),
      Matches = n
    )
  }, striped = TRUE, hover = TRUE, small = TRUE)
  
  # -- Current 4 samples for this page -------------------------------------------
  current_samples <- reactive({
    samples <- filtered_samples()
    page    <- current_page()
    start_i <- (page - 1L) * n_per_page + 1L
    end_i   <- min(start_i + n_per_page - 1L, nrow(samples))
    if (start_i > nrow(samples)) return(samples[0, ])
    samples[start_i:end_i, ]
  })
  
  output$grid_title <- renderText({
    paste0(input$filter_col, " = ", input$filter_val,
           "  (", nrow(filtered_samples()), " total matches)")
  })
  
  # -- Plot grid -------------------------------------------------------------------
  output$plot_grid <- renderPlot({
    samples <- current_samples()
    
    if (nrow(samples) == 0) {
      return(
        ggplot() +
          annotate("text", x = 0, y = 0, label = "No samples match this filter.",
                   size = 6, color = "grey50") +
          theme_void()
      )
    }
    
    plots <- lapply(seq_len(nrow(samples)), function(i) {
      ds  <- samples$dataset[i]
      sid <- samples$sampleid[i]
      
      tryCatch({
        ggPlotDrugCurve(
          obj          = dfps,
          dataset      = ds,
          sampleid     = sid,
          time_unified = time_unified,
          plot.type    = "vc",
          thresholds   = c(30, -30, -70)
        ) +
          ggtitle(paste0(ds, ": ", sid))
      }, error = function(e) {
        ggplot() +
          annotate("text", x = 0, y = 0,
                   label = paste0("Error plotting\n", sid), size = 4, color = "red") +
          theme_void()
      })
    })
    
    # Pad to 4 with blank plots if fewer than 4 on the last page
    while (length(plots) < n_per_page) {
      plots[[length(plots) + 1]] <- ggplot() + theme_void()
    }
    
    wrap_plots(plots, ncol = 2, nrow = 2)
  })
}

# -----------------------------------------------------------------------------
shinyApp(ui, server)
