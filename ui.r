suppressPackageStartupMessages({
  library(shiny)
  library(ga.data)
  #  library(bettertrace)
  library(shinyjs)
})

shinyUI(fluidPage(
  
  useShinyjs(),
  ## Application title
  ## headerPanel("Plate Analyzer"),
  
  tags$head(
    tags$style("#diPlot {height:60vh !important;}"),
    tags$link( rel="stylesheet", type="text/css", href="extra-styles.css" )
  ),
  
  tabsetPanel(
    
    tabPanel(
      
      "MHI: Get XML file for selected sample",
      
      wellPanel(
        fluidRow(
          
          ## COL 1-9
          
          
          ## Controls:
          wellPanel(
            fluidRow(
              
              column(4,checkboxInput("qcc30_filter", label="QC on/off", value=TRUE)),
              column(4,textOutput("FileQuality")
              )
            )
          )
        ),
        fluidRow(
          
          column(
            4,
            fileInput("bc_file", label=h4("Select result [csv] file"),
                      accept="csv" )
          ),
          
          
          column(
            2,
            selectInput(
              "kitlot",
              label=h4("Select a Kit lot"),
              choices=local({
                ab <- available.batches()
                ab_m<-grepl("^M",ab)
                ab<-ab[ab_m]
                o <- order( ab, decreasing=TRUE )
                as.list(ab[o])
              }),
              selected = 1
            )),
          shinyjs::hidden(column(
            4,
            selectInput(
              "sample_xml",
              label=h4("Select a sample"),
              #start with some arbitrary chosen sample names
              choices=local({
                ab <- c("S1","S2","S3","S4","S5")
                as.list(ab)
                
              })
            ),
            id="show-sample-download"
          ))
        ),
        fluidRow(
         
          shinyjs::hidden(column(
            2,
            h4("XML file for the sample"),
            downloadButton("downloadResults3","Download",style="color:blue"),
            style="color:blue",
            id="download-button-column3"
          ))
        )
        
      )
      
      
      
    ),
    
    tabPanel(
      "QC Overview",
      
      wellPanel(
        
        fluidRow(
          column( 4, tableOutput("qcTableQCC30") )
        ),
        
        fluidRow(
          column( 4, tableOutput("qcTableQCC29") )
        ),
        fluidRow(
          column( 4, tableOutput("qcTableQCC33") )
        ),
        fluidRow(
          column( 4, tableOutput("qcTableQCC23") )
        )
      )
      
      
    )
  )        
))
