# easymeta: Shiny application
# Copyright (C) 2026 Aurelio Tobías, Cristian Tebé and Pau Satorra
# Licensed under the GNU General Public License, version 2.

# Packages
library(shiny)
library(meta)
library(metafor)
library(shinyWidgets)
library(bslib)
library(kableExtra)
library(shinycssloaders)
library(shinyjs)
library(data.table)

# Messages
app_messages <- list(
  file_type = "Please upload a CSV or Excel file (.csv, .xlsx or .xls).",
  file_read = "The file could not be read. Check that it is a valid CSV or Excel file.",
  columns = "The number of columns does not match the required data format. Please check Help.",
  empty = "The file contains no data rows.",
  headers = "Variable (column) names must be non-empty and unique.",
  numeric = "Numeric columns must contain finite numeric values with no missing values.",
  studies = "Please provide at least two studies.",
  interval = "Each effect estimate must lie within valid lower and upper 95% confidence limits.",
  positive_ratio = "Ratio estimates and their confidence limits must be positive.",
  effect = "Please select a valid effect size.",
  model = "Please select a valid statistical model.",
  no_data = "Upload a data file to begin.",
  settings = "Select the analysis settings, then run the analysis.",
  values = "Select values to display the results.",
  loaded = "Data loaded successfully.",
  complete = "Analysis completed successfully."
)
# Read uploaded files
read_app_file <- function(path, filename, sheet = 1) {
  ext <- tolower(tools::file_ext(filename))
  if (!ext %in% c("csv", "xlsx", "xls")) stop(app_messages$file_type, call. = FALSE)
  d <- tryCatch({
    if (ext == "csv") utils::read.csv(path, sep = ",", header = TRUE,
      check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
    else as.data.frame(readxl::read_excel(path, sheet = sheet, .name_repair = "minimal"))
  }, error = function(e) stop(app_messages$file_read, call. = FALSE))
  d
}
# Validate data
check_app_data <- function(d, columns, exact = FALSE) {
  if ((exact && ncol(d) != columns) || (!exact && ncol(d) < columns))
    stop(app_messages$columns, call. = FALSE)
  if (!nrow(d)) stop(app_messages$empty, call. = FALSE)
  if (anyNA(names(d)) || any(!nzchar(trimws(names(d)))) || anyDuplicated(names(d)))
    stop(app_messages$headers, call. = FALSE)
  invisible(d)
}


# Read uploaded data
read_uploaded_data <- function(path, filename, sheet = 1) {
  read_app_file(path, filename, sheet)
}

# Prepare and fit meta-analysis
prepare_analysis <- function(dat, source, type, effect, model, moderator) {
  raw <- identical(source, "2")
  required <- if (!raw) 5L else if (identical(type, "1")) 6L else if (identical(type, "2")) 8L else stop("Select a data type.")
  allowed <- if (!raw) 1:5 else if (type == "1") 1:3 else 4:5
  if (!source %in% c("1", "2") || !effect %in% as.character(allowed)) stop("Select a valid effect size and data source.")
  if (!model %in% c("1", "2", "3") || (model == "1" && !(raw && type == "1"))) stop(app_messages$model)
  check_app_data(dat, required)
  if (nrow(dat) < 2L) stop(app_messages$studies)
  if (anyDuplicated(names(dat)) || any(!nzchar(names(dat)))) stop(app_messages$headers)
  for (j in 3:required) {
    dat[[j]] <- suppressWarnings(as.numeric(as.character(dat[[j]])))
    if (any(!is.finite(dat[[j]]))) stop(app_messages$numeric)
  }
  if (!raw) {
    if (any(dat[[4]] >= dat[[5]] | dat[[3]] < dat[[4]] | dat[[3]] > dat[[5]])) stop(app_messages$interval)
    if (effect %in% c("1", "2") && any(dat[3:5] <= 0)) stop(app_messages$positive_ratio)
  } else if (type == "1") {
    if (any(as.matrix(dat[3:6]) %% 1 != 0) || any(dat[[4]] <= 0 | dat[[6]] <= 0) || any(dat[[3]] < 0 | dat[[5]] < 0 | dat[[3]] > dat[[4]] | dat[[5]] > dat[[6]])) stop("Counts must be integers: sample sizes > 0 and 0 <= events <= sample size.")
  } else {
    if (any(dat[[3]] < 2 | dat[[6]] < 2 | dat[[3]] %% 1 != 0 | dat[[6]] %% 1 != 0)) stop("Each sample size must be an integer of at least two.")
    if (any(dat[[5]] <= 0 | dat[[8]] <= 0)) stop("Standard deviations must be positive.")
  }
  moderator_values <- NULL
  if (!identical(moderator, "No variable chosen")) {
    if (!moderator %in% names(dat)[seq_len(ncol(dat)) > required]) stop("Select an additional column for heterogeneity.")
    moderator_values <- dat[[moderator]]
    if (anyNA(moderator_values) || (is.numeric(moderator_values) && any(!is.finite(moderator_values))) || any(trimws(as.character(moderator_values)) == "")) stop("The heterogeneity variable contains missing or invalid values.")
    if (length(unique(moderator_values)) < 2) stop("The heterogeneity variable must have at least two distinct values.")
    if (is.character(moderator_values)) moderator_values <- factor(moderator_values)
  }
  work <- data.frame(study = paste(dat[[1]], dat[[2]], sep = ", "))
  if (!is.null(moderator_values)) work$.moderator <- moderator_values
  sm <- c("OR", "RR", "RD", "MD", "SMD")[as.integer(effect)]
  common <- model != "3"
  args <- list(studlab = work$study, data = work, sm = sm, common = common,
               random = !common, method.tau = "DL", method.random.ci = "classic",
               text.common = "Fixed effects model", text.w.common = "fixed")
  if (!raw) {
    transform <- if (effect %in% c("1", "2")) log else identity
    args$TE <- transform(dat[[3]])
    args$seTE <- (transform(dat[[5]]) - transform(dat[[4]])) / (2 * qnorm(0.975))
    engine <- meta::metagen
    fit <- do.call(engine, args)
  } else if (type == "1") {
    args <- c(args, list(event.e = dat[[3]], n.e = dat[[4]], event.c = dat[[5]], n.c = dat[[6]], method = if (model == "1") "MH" else "Inverse"))
    engine <- meta::metabin
    fit <- do.call(engine, args)
  } else {
    args <- c(args, list(n.e = dat[[3]], mean.e = dat[[4]], sd.e = dat[[5]], n.c = dat[[6]], mean.c = dat[[7]], sd.c = dat[[8]]))
    engine <- meta::metacont
    fit <- do.call(engine, args)
  }
  if (sum(is.finite(fit$TE) & is.finite(fit$seTE) & fit$seTE > 0) < 2L) stop("At least two studies must have estimable effects and positive standard errors.")
  list(meta = fit, data = dat, moderator = moderator_values, moderator_name = moderator,
       model = model, effect = effect, engine = engine, args = args)
}

# Subgroup meta-analysis
fit_subgroup <- function(result) {
  if (!is.factor(result$moderator)) stop("Choose a categorical heterogeneity variable.")
  args <- result$args
  args$subgroup <- result$moderator
  args$subgroup.name <- result$moderator_name
  do.call(result$engine, args)
}

# Meta-regression
fit_regression <- function(result) {
  if (is.null(result$moderator)) stop("Choose a heterogeneity variable.")
  meta::metareg(result$meta, ~ .moderator, method.tau = "DL", method.random.ci = "classic")
}


# Interface helpers
chart_output <- function(id, height) {
  div(class = "plot-frame",
      div(class = "plot-canvas", withSpinner(plotOutput(id, width = "100%", height = paste0(height, "px")))))
}

error_text <- function(message) {
  paste0("Error: ", sub("^(Error|error):[[:space:]]*", "", message))
}

# User interface
ui <- fluidPage(
  tags$head(tags$link(rel = "stylesheet", href = "errors.css"),
            tags$script(src = "errors.js")),
  windowTitle = "META-ANALYSIS MADE EASY",
  useShinyjs(),
  theme = bslib::bs_theme(
    version=5,
    bootswatch = "flatly"
  ),
  tags$head(tags$style(HTML("
    /* Shared Home dimensions for easymeta and easydlnm. */
    .home-cover h1 { line-height: 1.2; height: 2.4em; display: flex;
      align-items: center; justify-content: center; }
    .home-description { min-height: 3em; display: flex;
      align-items: center; justify-content: center; }
    @media (max-width: 767px) {
      .home-cover h1 { height: 4.8em; }
      .home-description { min-height: 4.5em; }
      .home-credits p { min-height: 4.5em; display: flex;
        align-items: center; justify-content: center; }
    }
"))),
  tags$head(tags$style(HTML("
    body { background: #f5f7fa; }
    .container-fluid { max-width: 1400px; }
    .app-shell { margin: 24px auto; }
    .nav-tabs .nav-link.active, .nav-tabs .nav-item.show .nav-link,
    .nav-tabs > li.active > a { background-color: #E8F3F1; color: #285e50;
      border-color: #d3d3d3 #d3d3d3 #E8F3F1; box-shadow: none; }
    .nav-tabs .nav-link:hover { color: #285e50; background-color: #f0f8f6; }
    .tab-content { padding-top: 24px; }
    .well { background: white; }
    .panel-heading-title { font-size: 20px; line-height: 1.25; margin: 0 0 14px;
      width: 100%; box-sizing: border-box; overflow-wrap: break-word;
      border: 1px solid #d3d3d3; border-radius: 4px; background: #E8F3F1; padding: 14px 18px; }
    .home-cover { max-width: 1000px; margin: 0 auto 24px; padding: 18px 24px;
      background: white; border: 1px solid #d3d3d3; border-radius: 4px; text-align: center; }
    .home-cover h1 { color: #398873; font-size: clamp(24px, 3vw, 36px); margin: 12px 0 28px; }
    .home-description { color: #398873; max-width: 700px; margin: 28px auto 12px; font-size: 20px; line-height: 1.5; }
    .home-credits { max-width: 1000px; margin: 0 auto 24px; padding: 16px 24px;
      border: 1px solid #d3d3d3; border-radius: 4px; background: white;
      color: #398873; text-align: center; font-size: 15px; }
    .home-credits p { margin: 0; }
    .home-mark { width: min(280px, 65vw); aspect-ratio: 280 / 310; margin: 0 auto; }
    .home-mark img { display: block; width: 100%; height: 100%; }
    #data { padding: 0; margin: 0; background: transparent; border: 0; box-shadow: none; }
    .plot-frame { max-width: 1000px; margin: 0 auto 20px; overflow-x: auto;
      padding: 16px; background: white; border: 1px solid #d3d3d3; border-radius: 4px; }
    .plot-canvas { min-width: 700px; }
    .btn { margin-bottom: 5px; }
    .btn-primary { margin-top: 16px; }
    #go { box-shadow: 0 3px 0 #285e50; transition: transform 0.08s ease, box-shadow 0.08s ease; }
    #go:active { transform: translateY(3px); box-shadow: inset 0 2px 4px rgba(0, 0, 0, 0.2); }
    pre { white-space: pre-wrap; background: white; border: 1px solid #d3d3d3;
      border-radius: 4px; padding: 18px 24px; }
    .table { background: white; }
    .help-step { border: 1px solid #d3d3d3; border-radius: 4px;
      background: white; padding: 18px 24px; margin-bottom: 20px; }
    .help-step > :first-child { margin-top: 0; }
    .help-step > :last-child { margin-bottom: 0; }
    .help-step h5 { margin-top: 24px; }
  "))),
  div(class = "app-shell",
      tabsetPanel(id="menu",
                 tabPanel("Home",
                          div(class = "home-cover",
                              h1("easymeta – Meta-analysis made easy"),
                              div(class = "home-mark",
                                  tags$img(src = "easymeta_logo_matched.svg", alt = "easymeta forest plot emblem")),
                              p(class = "home-description",
                                "Free online software for conducting pairwise meta-analysis in R, built with Shiny.")),
                          div(class = "home-credits",
                              p("Copyright (C) 2026 Aurelio Tobías, Cristian Tebé, and Pau Satorra. Licensed under the GNU General Public License, version 2."))
                 ),
                 tabPanel("Data",
                   sidebarLayout(
                     sidebarPanel(
                       wellPanel(id = "data",
                         h4(class = "panel-heading-title", "Load data"),
                         fileInput("file", "Upload data", placeholder = "", accept = c(".csv", ".xlsx", ".xls")),
                         uiOutput("excel_sheet_control"),
                         uiOutput("ui_data"), uiOutput("ui_param_calc"))),
                     mainPanel(uiOutput("upload_message"), uiOutput("data_preview_heading"), uiOutput("data_preview")))
                 ),
                 tabPanel("Forest plot",
                          sidebarLayout(
                            sidebarPanel(
                              h4(class = "panel-heading-title", "Forest plot"),
                              uiOutput("forest_settings"),
                              uiOutput("forest_prediction_control"),
                              uiOutput("forest_download")),
                            mainPanel(uiOutput("forest_status"), uiOutput("forest")))
                 ),
                 tabPanel("Funnel plot",
                          sidebarLayout(
                            sidebarPanel(
                              h4(class = "panel-heading-title", "Funnel plot"),
                              uiOutput("funnel_settings"),
                              uiOutput("funnel_download")),
                            mainPanel(uiOutput("funnel_status"), uiOutput("funnel")))
                 ),
                 tabPanel("Subgroup",
                          sidebarLayout(
                            sidebarPanel(
                              h4(class = "panel-heading-title", "Subgroup"),
                              uiOutput("subgroup_settings"),
                              uiOutput("subgroup_download")),
                            mainPanel(uiOutput("subgroup_status"), uiOutput("subgroup")))
                 ),
                 tabPanel("Meta-regression",
                            sidebarLayout(
                            sidebarPanel(
                              h4(class = "panel-heading-title", "Meta-regression"),
                              uiOutput("mr_settings"),
                              uiOutput("mr_download")),
                            mainPanel(uiOutput("mr_status"), uiOutput("mr")))
                 ),
                 tabPanel("Help",
                          tabsetPanel(
                            tabPanel("How to use the app",
                              div(class = "help-step", HTML("
                                <h4>Step 1. Load your data</h4>
                                <p>easymeta performs pairwise meta-analysis.</p>
                                <p>In the <b>Data</b> menu, click <b>Upload data</b> and choose a comma-separated CSV file (.csv) or an Excel workbook (.xlsx or .xls). For Excel, select the <b>Excel worksheet</b>.</p>
                                <p>The file must contain one row per study and include at least two studies. The first row must contain variable names, which can be named freely. The columns must follow the order shown for each format below.</p>
                                <h5>Summary statistics</h5>
                                <p>If each study provides an effect estimate and its 95% confidence interval, select <b>Summary statistics</b> in <b>Source of data</b>. The data file must contain at least <b>5 variables (columns)</b>, in this order:</p>
                                <ol>
                                  <li>Study name or identifier.</li>
                                  <li>Year of publication.</li>
                                  <li>Effect estimate.</li>
                                  <li>Lower 95% confidence limit.</li>
                                  <li>Upper 95% confidence limit.</li>
                                </ol>
                                
                                <h5>Raw data: binary outcome</h5>
                                <p>For binary outcomes, select <b>Raw data</b> in <b>Source of data</b>, then <b>2x2 table</b> in <b>Type of data</b>. The data file must contain at least <b>6 variables (columns)</b>, in this order:</p>
                                <ol>
                                  <li>Study name or identifier.</li>
                                  <li>Year of publication.</li>
                                  <li>Number of events in the intervention group.</li>
                                  <li>Total participants in the intervention group.</li>
                                  <li>Number of events in the control group.</li>
                                  <li>Total participants in the control group.</li>
                                </ol>
                                
                                <h5>Raw data: continuous outcome</h5>
                                <p>For continuous outcomes, select <b>Raw data</b> in <b>Source of data</b>, then <b>Table of means</b> in <b>Type of data</b>. The data file must contain at least <b>8 variables (columns)</b>, in this order:</p>
                                <ol>
                                  <li>Study name or identifier.</li>
                                  <li>Year of publication.</li>
                                  <li>Number of participants in the intervention group.</li>
                                  <li>Mean in the intervention group.</li>
                                  <li>Standard deviation in the intervention group.</li>
                                  <li>Number of participants in the control group.</li>
                                  <li>Mean in the control group.</li>
                                  <li>Standard deviation in the control group.</li>
                                </ol>
                                
                                <h5>Optional variables for heterogeneity</h5>
                                <p>To explore heterogeneity, add additional variables after the required columns. Use string or text values for categorical variables (e.g., Low, High), and numeric values for continuous variables.</p>
                              ")),
                              div(class = "help-step", HTML("
                                <h4>Step 2. Choose the analysis</h4>
                                <p>In the <b>Data</b> menu, use <b>Parameters</b> to select:</p>
                                <ul>
                                  <li><b>Choose effect size</b>: odds ratio (OR), risk ratio (RR), risk difference (RD), mean difference (MD) or standardized mean difference (SMD).</li>
                                  <li><b>Choose statistical model</b>: a fixed-effects model using inverse variance (Fixed IV) or a random-effects model with DerSimonian–Laird estimation of heterogeneity (Random DL). For binary raw data, fixed-effects using Mantel–Haenszel (Fixed MH) is also available.</li>
                                  <li><b>Choose variable to explain heterogeneity</b>: optionally, select a variable to explore heterogeneity between studies. Choose a categorical variable for subgroup analysis or meta-regression, or a continuous variable for meta-regression only. Otherwise, leave <b>No variable chosen</b>.</li>
                                </ul>
                                <p>Click <b>Run analysis</b> to run the analysis.</p>
                              ")),
                              div(class = "help-step", HTML("
                                <h4>Step 3. View results</h4>
                                <p>Select the tab for the results you want to view:</p>
                                <ul>
                                  <li><b>Forest plot</b>: shows the effect estimate and 95% confidence interval for each study, together with the pooled estimate from the selected model. For a random-effects model, select <b>Show prediction interval</b> to display the range in which the true effect of a new study is expected to lie.</li>
                                  <li><b>Funnel plot</b>: shows the funnel plot to <b>check for publication bias and small-study effects</b>. Begg’s rank correlation test assesses funnel plot asymmetry.</li>
                                  <li><b>Subgroup</b>: shows the forest plot for a subgroup meta-analysis according to the categories of the variable selected to explore heterogeneity. This requires a categorical variable.</li>
                                  <li><b>Meta-regression</b>: shows the meta-regression model estimates to explore heterogeneity according to the selected variable, which can be categorical or continuous. For continuous variables, a bubble plot shows the fitted relationship. For categorical variables, the first category in alphabetical order is the reference.</li>
                                </ul>
                                <p>All plots can be downloaded as PDF files.</p>
                              "))
                            ),
                            tabPanel("About",
                              div(class = "help-step",
                                p(strong("Meta-analysis made easy"),
                                  " is a Shiny web application that provides an easy-to-use interface for conducting pairwise meta-analysis and visualising results, using the R package ",
                                  tags$a(href = "https://link.springer.com/book/10.1007/978-3-319-21416-0",
                                         target = "_blank", rel = "noopener noreferrer", "meta"),
                                  paste0(" (version ", as.character(package_version(getNamespaceVersion("meta"))), ")."))),
                              div(class = "help-step",
                                p("For additional features not available in this application, we recommend using the ",
                                  tags$a(href = "https://cran.r-project.org/package=meta",
                                         target = "_blank", rel = "noopener noreferrer",
                                         style = "text-decoration: underline;", "meta package"),
                                  " directly in R.")),
                              div(class = "help-step",
                                p(strong("Authors:")),
                                tags$ul(
                                  tags$li("Aurelio Tobías (", tags$a(href = "mailto:aurelio.tobias@idaea.csic.es", "aurelio.tobias@idaea.csic.es"), ")"),
                                  tags$li("Cristian Tebé (", tags$a(href = "mailto:ctebe@igtp.cat", "ctebe@igtp.cat"), ")"),
                                  tags$li("Pau Satorra (", tags$a(href = "mailto:psatorra@igtp.cat", "psatorra@igtp.cat"), ")"))),
                              div(class = "help-step", style = "background: #E8F3F1;",
                                p(strong("easymeta"), ", version 3.0.0 (Dec. 2026)"))

                          )
                          )
                          
                 )
      )
  )
)

# Server
server <- function(input, output, session){
  persistent_error <- reactiveVal(NULL)
  showToast <- function(type, text) {
    if (type == "error") persistent_error(error_text(text))
  }

  # Data upload and validation
  rdata<-reactiveValues(df=NULL,
                        df_go=NULL,
                        text="No data uploaded yet...",
                        meta=NULL)
  
  excel_sheets <- reactiveVal(character())
  selected_sheet <- reactiveVal(NULL)
  observeEvent(input$file, {
    persistent_error(NULL)
    sheets <- character()
    if (tolower(tools::file_ext(input$file$name)) %in% c("xlsx", "xls")) {
      sheets <- tryCatch(readxl::excel_sheets(input$file$datapath),
        error = function(e) {
          persistent_error(error_text(app_messages$file_read))
          character()
        })
    }
    excel_sheets(sheets)
    selected_sheet(if (length(sheets)) sheets[[1]] else NULL)
  }, priority = 200)

  output$excel_sheet_control <- renderUI({
    req(input$file)
    sheets <- excel_sheets()
    if (!length(sheets)) return(NULL)
    selectInput("excel_sheet", "Excel worksheet", choices = sheets, selected = sheets[[1]])
  })
  observeEvent(input$excel_sheet, {
    if (input$excel_sheet %in% excel_sheets()) selected_sheet(input$excel_sheet)
  })

  observeEvent(list(input$file, selected_sheet()), {
    req(input$file)
    persistent_error(NULL)
    rdata$df <- NULL
    rdata$df_go <- NULL
    rdata$text <- "No data uploaded yet"
    rdata$meta <- NULL
    tryCatch({
      dat <- read_uploaded_data(input$file$datapath, input$file$name,
        sheet = if (is.null(selected_sheet())) 1 else selected_sheet())
      check_app_data(dat, 5L)
      dat[, 1] <- as.character(dat[, 1])
      dat[, 2] <- as.character(dat[, 2])
      for (j in 3:5) dat[, j] <- suppressWarnings(as.numeric(dat[, j]))
      if (any(!is.finite(as.matrix(dat[, 3:5])))) stop(app_messages$numeric)
      rdata$df <- dat
      rdata$text <- app_messages$loaded
    }, error = function(e) persistent_error(error_text(conditionMessage(e))))
  })

  observeEvent(rdata$df,{
    if(!is.null(rdata$df)){
      updateTabsetPanel(session,
                        inputId = "menu",
                        selected="Data")
    }
  })

  output$upload_message <- renderUI({
    if (!is.null(persistent_error())) return(tags$pre(class = "app-error", persistent_error()))
    if (is.null(rdata$df)) return(tags$pre(app_messages$no_data))
    tags$pre(app_messages$loaded)
  })

  # Data and analysis controls
  output$ui_data <- renderUI({
    if(!is.null(rdata$df)){
      tagList(
        hr(),
        selectInput("source_data","Source of data",choices=c(" "=0,"Summary statistics"=1,"Raw data"=2)),
        uiOutput("ui_type_data")
      )
    }else{
      NULL
    }
  })
  
  output$ui_type_data <- renderUI({
    if(!is.null(rdata$df) && !is.null(input$source_data)){
      if(input$source_data=="2"){
        selectInput("type_data","Type of data",choices=c(" "=0,"2x2 table"=1,"Table of means"=2))
      }
    }
  })
  
  output$ui_param_calc <- renderUI({
    if(!is.null(rdata$df) && !is.null(input$source_data)){
      if(input$source_data=="1"){

        varhet <- "No variable chosen"
        if(ncol(rdata$df)>5) varhet <- c("No variable chosen",names(rdata$df)[6:ncol(rdata$df)])

        tagList(
          h4(class = "panel-heading-title", "Parameters"),
          selectInput("effsize","Choose effect size", choices=c(" "=0,"Odds Ratio"=1, "Risk Ratio"=2, "Risk Difference"=3, "Mean Difference"=4,"Standardized Mean Difference"=5),selected="0"),
          selectInput("model","Choose statistical model", choices=c(" "=0,"Fixed IV"=2,"Random DL"=3),selected="0"),
          selectInput("varhet","Choose variable to explain heterogeneity", choices=varhet),
          hr(),
          actionButton("go", "Run analysis", icon = icon("sync"), class = "btn-primary w-100")
        )

      }else if(input$source_data=="2"){
        if(!is.null(input$type_data)){
          if(input$type_data=="1"){
            if(ncol(rdata$df)>=6){
              varhet <- "No variable chosen"
              if(ncol(rdata$df)>6) varhet <- c("No variable chosen",names(rdata$df)[7:ncol(rdata$df)])
              
              tagList(
                h4(class = "panel-heading-title", "Parameters"),
                selectInput("effsize","Choose effect size", choices=c(" "=0,"Odds Ratio"=1, "Risk Ratio"=2, "Risk Difference"=3),selected="0"),
                selectInput("model","Choose statistical model",choices=c(" "=0,"Fixed MH"=1,"Fixed IV"=2,"Random DL"=3),selected="0"),
                selectInput("varhet","Choose variable to explain heterogeneity", choices=varhet),
                hr(),
                actionButton("go", "Run analysis", icon = icon("sync"), class = "btn-primary w-100")
              )
            }
          }else if(input$type_data=="2"){
            
              if(ncol(rdata$df)>=8){
                
                  varhet <- "No variable chosen"
                  if(ncol(rdata$df)>8) varhet <- c("No variable chosen",names(rdata$df)[9:ncol(rdata$df)])
                  
                  tagList(
                    h4(class = "panel-heading-title", "Parameters"),
                    selectInput("effsize","Choose effect size", choices=c(" "=0, "Mean Difference"=4, "Standardized Mean Difference"=5),selected="0"),
                    selectInput("model","Choose statistical model", choices=c(" "=0,"Fixed IV"=2,"Random DL"=3),selected="0"),
                    selectInput("varhet","Choose variable to explain heterogeneity", choices=varhet),
                    hr(),
                    actionButton("go", "Run analysis", icon = icon("sync"), class = "btn-primary w-100")
                  )
                
              }
            
          }else{
              HTML("<i>Please select a data type.</i>")
            }
        }
      }else{
        HTML("<i>Please select a data source.</i>")
      }
    }
  })
  
  observeEvent(c(input$source_data,input$type_data),{
    req(rdata$df, input$source_data)
    if(input$source_data=="2"){
      if(!is.null(input$type_data)){
        if(input$type_data=="1" & ncol(rdata$df)<6){
          showToast(
            "error",
            app_messages$columns
          )
        }else if(input$type_data=="2" & ncol(rdata$df)<8){
          showToast(
            "error",
            app_messages$columns
          )
        }
      }
    }
  })

  # Analysis state and model fitting
  analysis <- reactiveVal(NULL)
  init <- reactiveVal(TRUE)
  observeEvent(list(rdata$df, input$source_data, input$type_data,
                    input$effsize, input$model, input$varhet), {
    analysis(NULL)
    rdata$meta <- NULL
    rdata$df_go <- NULL
    init(TRUE)
  }, priority = 100, ignoreNULL = FALSE)

  observeEvent(input$go, {
    persistent_error(NULL)
    req(rdata$df, input$source_data, input$effsize, input$model, input$varhet)
    analysis(NULL)
    rdata$meta <- NULL
    init(TRUE)
    result <- tryCatch(
      {
        fitted <- prepare_analysis(rdata$df, input$source_data, input$type_data,
                                   input$effsize, input$model, input$varhet)

        fitted
      },
      error = function(e) {
        persistent_error(error_text(conditionMessage(e)))
        NULL
      })
    if (is.null(result)) return()
    analysis(result)
    rdata$df_go <- result$data
    rdata$meta <- result$meta
    init(FALSE)
    updateTabsetPanel(session, "menu", selected = "Forest plot")
  })

  # Results and download controls
  result_settings <- reactive({
    result <- analysis()
    if (is.null(result)) return(if (is.null(rdata$df)) app_messages$no_data else app_messages$settings)
    paste0("Studies: ", result$meta$k,
           "\nEffect size: ", result$meta$sm,
           "\nModel: ", c("Fixed MH", "Fixed IV", "Random DL")[as.integer(result$model)])
  })
  for (panel in c("forest", "funnel", "subgroup", "mr")) local({
    name <- panel
    output[[paste0(name, "_status")]] <- renderUI({
      if (!is.null(persistent_error())) return(tags$pre(class = "app-error", persistent_error()))
      if (!is.null(analysis())) return(NULL)
      tags$pre(result_settings())
    })
    output[[paste0(name, "_settings")]] <- renderUI({
      if (is.null(analysis())) return(NULL)
      text <- result_settings()
      result <- analysis()
      if (name %in% c("subgroup", "mr") && !is.null(result$moderator))
        text <- paste0(text, "\nHeterogeneity variable: ", result$moderator_name)
      tags$pre(text)
    })
    output[[paste0(name, "_download")]] <- renderUI({
      result <- analysis()
      if (is.null(result)) return(NULL)
      if (name == "subgroup" && !is.factor(result$moderator)) return(NULL)
      if (name == "mr" && !is.numeric(result$moderator)) return(NULL)
      id <- c(forest = "down_forest", funnel = "down_funnel",
              subgroup = "down_subgroup", mr = "down_mr_cont")[[name]]
      downloadButton(id, "Download (PDF)")
    })
  })

  subgroup_model <- reactive({
    req(analysis())
    tryCatch(fit_subgroup(analysis()), error = function(e) {
      validate(need(FALSE, error_text(conditionMessage(e))))
    })
  })
  regression_model <- reactive({
    req(analysis())
    tryCatch(fit_regression(analysis()), error = function(e) {
      validate(need(FALSE, error_text(conditionMessage(e))))
    })
  })

  # Data preview
  output$data_preview_heading <- renderUI({
    if (is.null(rdata$df)) return(NULL)
    h4(class = "panel-heading-title", "Data preview")
  })

  output$data_preview <- renderUI({
    if(!is.null(rdata$df)){
      htmlOutput("go_data_preview") %>% 
        withSpinner()
    }else{
      uiOutput("ini_data_preview")
    }
  })
  
  output$go_data_preview <- renderText({
    if(!is.null(rdata$df)){
    dat <- rdata$df
    if(!is.null(input$go)){
      if(identical(input$source_data, "1") && !is.null(input$effsize) && input$effsize != "0"){
        eff <- c("OR","RR","RD","MD","SMD")[as.numeric(input$effsize)]
        names(dat)[3:5] <- c(eff,paste(eff,"Low"),paste(eff,"Upp"))
      }
    }
    kable(dat,escape=TRUE)%>%
      kable_styling(bootstrap_options = c("striped", "hover")) %>%
      scroll_box(width = "100%", height = "760px")
    }
  })
  
  output$ini_data_preview <- renderUI({ NULL })

  output$forest <- renderUI({
    if(!is.null(rdata$df)){
      if(!init()){
        tagList(
        tabsetPanel(tabPanel("Plot", chart_output("go_forest", chart_height())))
        )
      }else{
        uiOutput("ini_forest_calc")
      }
    }else{
      uiOutput("ini_forest")
    }
  })
  
  chart_height <- reactive({
    req(analysis())
    max(520, 200 + 24 * nrow(analysis()$data) +
          if (is.factor(analysis()$moderator)) 50 * nlevels(analysis()$moderator) else 0)
  })

  output$forest_prediction_control <- renderUI({
    result <- analysis()
    if (is.null(result) || result$model != "3") return(NULL)
    checkboxInput("show_prediction", "Show prediction interval", value = FALSE)
  })

  show_forest_prediction <- reactive({
    req(analysis())
    analysis()$model == "3" && isTRUE(input$show_prediction)
  })

  # Forest plot
  forest_plot <- function(){
    req(analysis())
    forest(analysis()$meta, common = analysis()$model != "3",
           random = analysis()$model == "3", prediction = show_forest_prediction(),
           details = FALSE, print.tau2 = TRUE, digits.pval.Q = 3, leftcols = "studlab",
           fontsize = 12, spacing = 1.25, plotwidth = "6.5cm", col.square = "#398873", col.diamond = "#398873")
  }

  output$down_forest <- downloadHandler(
    filename="meta_forest.pdf",
    content = function(file) {
      {

          pdf(file, width = 10, height = chart_height() / 96,
              pointsize = 12, family = "sans", useDingbats = FALSE)
          on.exit(dev.off(), add = TRUE)
          forest_plot()

        }
      
    }
  )
  
  output$go_forest <- renderPlot({
    if(!is.null(input$go)){
    forest_plot()
    }
  })
  
  output$ini_forest <- renderUI({ NULL })
  
  output$ini_forest_calc <- renderUI({ NULL })

  output$funnel <- renderUI({
    if(!is.null(rdata$df)){
      if(!init()){
        tabsetPanel(
          tabPanel("Plot",
                   br(),
                   chart_output("go_funnel", chart_height())
          ),
          tabPanel("Summary",
                   uiOutput("warning_ui"),
                   verbatimTextOutput("sum_funnel")
          )
        )
      }else{
        uiOutput("ini_funnel_calc")
      }
    }else{
      uiOutput("ini_funnel")
    }
  })
  
  # Funnel plot
  funnel_plot <- function(){
    if(!is.null(rdata$meta)){
      par(family = "sans", cex = 1, mar = c(5, 5, 2, 2))
      funnel(rdata$meta, pch = 21, bg = "#78c2ad", col = "#285e50")
    }
  }
  
  output$warning_ui <- renderUI({
    if(!is.null(rdata$df)){
      if(nrow(rdata$df)<10) span(textOutput("warning_funnel"),style="color:red")
    }
  })
  output$warning_funnel <- renderText({
    "Warning: Number of studies (k<10) too small to test for small study effects"
  })
    
  output$sum_funnel <- renderPrint({
    if(!is.null(rdata$meta)){
    print(metabias(rdata$meta, method.bias="rank"))
    }
  })
  
  output$down_funnel <- downloadHandler(
    filename="meta_funnel.pdf",
    content = function(file) {
      {

          pdf(file, width = 10, height = chart_height() / 96,
              pointsize = 12, family = "sans", useDingbats = FALSE)
          on.exit(dev.off(), add = TRUE)
          funnel_plot()

        }
      
    }
  )
  
  output$go_funnel <- renderPlot({
    if(!is.null(input$go)){
        funnel_plot()
    }
  })
  
  output$ini_funnel <- renderUI({ NULL })
  
  output$ini_funnel_calc <- renderUI({ NULL })

  output$subgroup <- renderUI({
    if(!is.null(rdata$df)){
      if(!init()){
        if(input$varhet!="No variable chosen"){
        var <- rdata$df_go[,input$varhet]
        if(is.character(var) | is.factor(var)){
          tagList(
            tabsetPanel(tabPanel("Plot", chart_output("go_subgroup", chart_height())))
          )
        }else{
          uiOutput("ini_subgroup_2")
        }
        }else{
          uiOutput("ini_subgroup_3")
        }
      }else{
        uiOutput("ini_subgroup_calc")
      }
    }else{
      uiOutput("ini_subgroup")
    }
  })
  
  # Subgroup meta-analysis
  subgroup_plot <- function(){
    req(analysis())
    forest(subgroup_model(), common = analysis()$model != "3",
           random = analysis()$model == "3", prediction = analysis()$model == "3",
           details = FALSE, print.tau2 = TRUE, digits.pval.Q = 3, leftcols = "studlab",
           fontsize = 12, spacing = 1.25, plotwidth = "6.5cm", col.square = "#398873", col.diamond = "#398873")
  }

  output$down_subgroup <- downloadHandler(
    filename="meta_subgroup.pdf",
    content = function(file) {
      {

          pdf(file, width = 10, height = chart_height() / 96,
              pointsize = 12, family = "sans", useDingbats = FALSE)
          on.exit(dev.off(), add = TRUE)
          subgroup_plot()

        }
      
    }
  )
  
  output$go_subgroup <- renderPlot({
    if(!is.null(input$go)){
        subgroup_plot()
    }
  })
  
  output$ini_subgroup <- renderUI({ NULL })
  
  output$ini_subgroup_calc <- renderUI({ NULL })
  
  output$ini_subgroup_2 <- renderUI({ tags$p("Choose a categorical variable for subgroup analysis.", class = "text-muted") })
  
  output$ini_subgroup_3 <- renderUI({ tags$p("Choose a variable to explain heterogeneity.", class = "text-muted") })

  output$mr <- renderUI({
    if(!is.null(rdata$df)){
      if(!init()){
      if(input$varhet!="No variable chosen"){
        var <- rdata$df_go[,input$varhet]
        if(is.character(var) | is.factor(var)){
          tabsetPanel(
            tabPanel("Summary",
                     verbatimTextOutput("go_mr_fact") %>% 
                       withSpinner()
            )
          )
        }else if(is.numeric(var)){
          tabsetPanel(
            tabPanel("Plot",
                     br(),
                     chart_output("go_mr_cont_plot", chart_height())
            ),
            tabPanel("Summary",
                     verbatimTextOutput("go_mr_cont_print") %>% 
                       withSpinner()
            )
          )
        }else{
          uiOutput("ini_mr_3")
        }
      }else{
        uiOutput("ini_mr_2")
      }
    }else{
      uiOutput("ini_mr_calc")
      }
    }else{
      uiOutput("ini_mr")
    }
  })
  
  print_regression <- function() {
    out <- capture.output(print(regression_model()))
    cat(gsub("common[ -]effects? model", "Fixed effects model", out, ignore.case = TRUE), sep = "\n")
  }
  output$go_mr_fact <- renderPrint({ print_regression() })
  output$go_mr_cont_print <- renderPrint({ print_regression() })

  mr_cont_plot <- function(){
    par(family = "sans", cex = 1, mar = c(5, 5, 2, 2))
    bubble(regression_model(), bg = "#78c2ad", col = "#285e50")
  }

  output$down_mr_cont <- downloadHandler(
    filename="meta_bubble.pdf",
    content = function(file) {
      {

          pdf(file, width = 10, height = chart_height() / 96,
              pointsize = 12, family = "sans", useDingbats = FALSE)
          on.exit(dev.off(), add = TRUE)
          mr_cont_plot()

        }
      
    }
  )
  
  output$go_mr_cont_plot <- renderPlot({
    if(!is.null(input$go)){
        mr_cont_plot()
    }
  })
  
  output$ini_mr <- renderUI({ NULL })
  
  output$ini_mr_calc <- renderUI({ NULL })
  
  # Meta-regression
  output$ini_mr_2 <- renderUI({ tags$p("Choose a variable to explain heterogeneity.", class = "text-muted") })
  
  output$ini_mr_3 <- renderUI({ tags$p("Choose a numeric or categorical variable.", class = "text-muted") })
  
}

# Run application
shinyApp(ui, server)

# End of app.R
