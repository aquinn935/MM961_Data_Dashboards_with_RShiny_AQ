library(shiny)
library(tidyverse)
library(nortest)
library(shinycssloaders)
library(ggiraph)
library(patchwork)

# loading the required data
data_a <- read.csv("thintin_site_A.csv")
data_b <- read.csv("thintin_site_B.csv")
products <- colnames(data_a)[-1]
min_date <- min(data_a$date)
max_date <- max(data_a$date)

ui <- fluidPage(
  tags$html(lang="en"),
  
  includeCSS("www/styles.css"),
  
    titlePanel("Residue Explorer"),
  
    sidebarLayout(
      
      sidebarPanel(width=2,
                   selectInput(inputId = "product", label = "Select the product:", choices=products),
                   
                   dateInput(inputId = "start_date", label = "Please select the start date:", 
                             value = min_date, min = min_date, max = max_date),
                   
                   dateInput(inputId = "end_date", label = "Please select the end date:",
                             value = max_date, min = min_date, max = max_date),
                   
                   numericInput(inputId = "run_threshold", label = "Run Threshold:", value = 70),
                   numericInput(inputId = "run_length", label = "Run Length:", value = 3, min = 2),
                   numericInput(inputId = "single_threshold", label = "Single Threshold:", value = 140)
      ),
  
    mainPanel(
      
      tabsetPanel(
        
        tabPanel("Investigation",
                 h3("Time Plot of Residue per tested part for chosen product"),
                 wellPanel(
                   girafeOutput(outputId = "time_plot") %>% withSpinner()
                 ),
                 br(),
                 h3("Tests identified for Investigation"),
                 wellPanel(
                   tableOutput(outputId = "flag_table") %>% withSpinner()
                 ),
                 ),
        
        tabPanel("Distribution",
                 h3("Number of results with exactly zero residue"),
                 wellPanel(
                   textOutput(outputId = "zero_residue")
                 ),
                 br(),
                 h3("Density Plot of Residue for chosen product"),
                 wellPanel(
                   plotOutput(outputId = "density_plot") %>% withSpinner()
                 ),
                 br(),
                 h3("Anderson-Darling Test result"),
                 wellPanel(
                   textOutput(outputId = "anderson_darling")
                 ))
      )
    )
  )
)

server <- function(input, output, session) {
  
  flag_points <- function(values, run_threshold = 70, run_length = 3, single_threshold = 140) {
    if (!is.numeric(values)) stop("`values` must be a numeric vector.")
    if (anyNA(values)) stop("`values` contains missing values")
    above <- values > run_threshold
    runs <- rle(above)
    in_long_run <- rep(runs$values & runs$lengths >= run_length, runs$lengths)
    in_long_run | values > single_threshold
  }
  
  filter_data <- reactive({
    data_a %>%
      select(c("date",(input$product))) %>%
      filter((date >= input$start_date) & (date <= input$end_date)) %>%
      drop_na((input$product))
  })
  
  flag_data <- reactive({
    filter_data() %>%
      add_column(flag = flag_points(filter_data()[,2], (input$run_threshold), 
                                    (input$run_length), (input$single_threshold))) %>%
      add_column(Day = rownames(filter_data()))
  })
  
  flag_data_filt <- reactive({
    flag_data() %>%
      filter((flag) == TRUE)
  })
  
  output$time_plot <- renderGirafe({
    gir_plot <- ggplot(flag_data(), aes(x = date, y = flag_data()[,2], group = flag)) + 
      geom_point_interactive(aes(shape=flag,
                                 tooltip = date,
                                 data_id = flag)) +
      labs(x = "Date", y = "Residue (µg per part)") + 
      theme_minimal()
    
    girafe(ggobj = gir_plot,
           option = list(
             opts_toolbar(saveaspng=TRUE),
             opts_tooltip(css= "background-color:white;
                          border:1px solid black;
                          colour:black;"),
             opts_zoom(min=0.8, max=5)
           ))
  })
  
  output$flag_table <- renderTable({
    flag_data_filt()[,1:2]
  })
  
  zero_count <- reactive({
    flag_data() %>%
      filter(.[[2]] == 0)
  })
  
  output$zero_residue <- renderText({
    nrow(zero_count())
  })
  
  density_plot_data <- reactive({
    flag_data() %>%
      filter(.[[2]] > 0)
  })
  
  output$density_plot <- renderPlot({
    ggplot(density_plot_data(), aes(x = density_plot_data()[,2])) + 
      geom_density(fill = "#2F7F7B") + 
      labs(x = "Residue (µg per part)", y = "Density") +
      theme_minimal()
  })
  
  ad_pvalue <- function(values) {
    nortest::ad.test(values)$p.value
  }
  
  output$anderson_darling <- renderText({
    round(ad_pvalue(density_plot_data()[,2]),5)
  })
  
}

shinyApp(ui, server)

