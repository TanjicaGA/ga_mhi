options( stringsAsFactors=FALSE )

suppressPackageStartupMessages({
  library(shiny)
  library(shinyjs)
  library(ga.data)
  library(ga.gamap)
  library(ga.utils)
  library(ga.gamapqc)
  library(foreach)
  library(ggplot2)
  library(purrr)
  library(stringr)
  library(ga.software.dd)
  library(dplyr)
  library(cowplot)
  library(tibble)
  library(writexl)
  library(XML)
  library(xml2)
  library(MHI)
})

testfile <- file.path( Sys.getenv("BIOINFORMATICS"), "Experiments/AID/AID20/AID200625/Data/PlateScans/AID200625 L2001 LX1819 LAR original.csv" )
testfile_R <- file.path( Sys.getenv("BIOINFORMATICS"), "Production/Kitlot/R2103/Data/PlateScans/Q2-015 R2103 LX1819 LO.csv" )
run.gamap.from.plate.data <- function(x, input, stop.at, ... ) {
  
  args <- list(
    x=x,
    batch = input$kitlot,
    start.from = "file",
    qc.check.qcc30 = input$qcc30_filter,
    thalys.model = FALSE,
    ...
  )
  
  if(!missing(stop.at))
    args$stop.at <- stop.at
  
  do.call( gamap, args )
  
}
run.mhi.from.plate.data <- function(x, input, stop.at, ... ) {
  
  args <- list(
    x=x,
    batch = input$kitlot,
    start.from = "file",
    qc.check.qcc30 = input$qcc30_filter,
    ...
  )
  
  if(!missing(stop.at))
    args$stop.at <- stop.at
  
  do.call(MHI, args )
  
}

run.gamap.batchcorrect.qcc29.from.plate.data <- function(x, input, stop.at, ... ) {
  
  args <- list(
    x=x,
    batch = input$kitlot,
    start.from = "file",
    qc.check.qcc30 = input$qcc30_filter,
    #qcc29.correction.variant="mean",
    stop.at="qcc",
    ...
  )
  
  if(!missing(stop.at))
    args$stop.at <- stop.at
  
  #do.call( gamap.batchcorrect.qcc29, args )
  do.call(gamap, args)
}


translate.probes <- function( probes, mode=c("probe","phylum","bacteria") ) {
  mode <- match.arg( mode )
  prn <- paste( probe.numbers( probes ) )
  switch(
    mode,
    probe = probe.codes(probes),
    phylum = prn,
    bacteria = unlist(report.bacteria.names())[prn]
  )
}

DEBUG <- FALSE

## Define server logic required to draw a histogram
shinyServer(function(input, output, session) {
  
  input_file <- function() {
    b <- input$bc_file
    if( DEBUG ) {
      b$datapath <- testfile
      b$name <- basename(testfile)
    }
    b
  }
  
  
  ## FUNCTIONS
  makeXml<-reactive({
   pd <- req(plateData())
   mhi_out <- req(mhi())
   mhi<-mhi_out$MHI
   rd<-req(norm_sig())
   rd<-qcc29.correct(rd, variant="mean")
   i.sample<-pd$Sample==input$sample_xml
   pd<-pd[i.sample,]
   
   mhi<-mhi[i.sample]
   rd<-rd[i.sample,]
    
 
    names(rd)<-probe.numbers(names(rd))
    
    sort_vec<-c("203","204","205","207","307","312","314","315","316","317","209","324","327","501","701","208")
    sort_vec<-c(sort_vec,"103","304","306","310","311","313","318","321","319")
    sort_vec<-c(sort_vec,"210","323","202","201","308","322","601","500")
    sort_vec<-c(sort_vec,"502","302","326","300","100","330","320","305")
    sort_vec<-c(sort_vec,"206","331","328","325","504","329","101")
    rd<-rd[sort_vec]
    con <- xmlOutputDOM(tag="report")
    con$addTag("version", "2")
    con$addTag("reportinfo",  close=FALSE)
    con$addTag("samplefile", sub( "\\.csv$","",input_file()$name, ignore.case=TRUE ))
    con$addTag("reportdate", Sys.Date())
    con$addTag("reporttime", substr(Sys.time(),11,19))
    con$addTag("reagentkitlot",input$kitlot)
    con$addTag("analysisdate", Sys.Date())
    con$addTag("appVersion", "7.1.0.0")
    con$closeTag()
    con$addTag("plate_error",  close=FALSE)
    con$addTag("num", "0")
    con$closeTag()
    con$addTag("samples",  close=FALSE)
  
    for (i in 1:length(mhi)){
      con$addTag("sample",  close=FALSE)
      con$addTag("functional_imbalance_profiles",  close=FALSE)
      
        con$addTag("profile1","Negative")
    
        con$addTag("profile2","Negative")
    
        con$addTag("profile3","Negative")
     
        con$addTag("profile4","Negative")
      
        con$addTag("profile5","Negative")
      
      
      con$closeTag() #functional profiles
      con$addTag("diversity",  close=FALSE)
      
      con$addTag("result","NaN")
    
      con$addTag("index","-1")
      con$closeTag() #diversity
      con$addTag("id",pd$Sample[i])
      con$addTag("physician","")
      con$addTag("salutation","")
      con$addTag("clinic","")
      con$addTag("addressLine1","")
      con$addTag("addressLine2","")
      con$addTag("aid","")
      con$addTag("requisition","")
      con$addTag("sampledate","")
      con$addTag("samplerecdate","")
      con$addTag("patientFirstName","")
      con$addTag("patientLastName","")
      con$addTag("dateofbirth","")
      con$addTag("personalId","")
      con$addTag("gender","")
      con$addTag("value",close=FALSE)
      con$addTag("bead","0000")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0001")
      con$addTag("raw_value",round(rd[names(rd)=="203"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0002")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0003")
      con$addTag("raw_value",round(rd[names(rd)=="205"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0004")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0005")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0006")
      con$addTag("raw_value",round(rd[names(rd)=="312"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0007")
      con$addTag("raw_value",round(rd[names(rd)=="314"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0008")
      con$addTag("raw_value",round(rd[names(rd)=="315"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0009")
      con$addTag("raw_value",round(rd[names(rd)=="316"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0010")
      con$addTag("raw_value",round(rd[names(rd)=="317"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0011")
      con$addTag("raw_value",round(rd[names(rd)=="209"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0012")
      con$addTag("raw_value",round(rd[names(rd)=="324"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0013")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0014")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0015")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0016")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0017")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0018")
      con$addTag("raw_value","NaN")
      con$closeTag() #value 
      con$addTag("value",close=FALSE)
      con$addTag("bead","0019")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0020")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0021")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0022")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0023")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0024")
      con$addTag("raw_value",round(rd[names(rd)=="318"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0025")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0026")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0027")
      con$addTag("raw_value",round(rd[names(rd)=="210"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0028")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0029")
      con$addTag("raw_value",round(rd[names(rd)=="323"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0030")
      con$addTag("raw_value",round(rd[names(rd)=="202"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0031")
      con$addTag("raw_value",round(rd[names(rd)=="201"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0032")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0033")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0034")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0035")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0036")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0037")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0038")
      con$addTag("raw_value",round(rd[names(rd)=="500"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0039")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0040")
      con$addTag("raw_value",round(rd[names(rd)=="302"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0041")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0042")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0043")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0044")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0045")
      con$addTag("raw_value",round(rd[names(rd)=="320"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0046")
      con$addTag("raw_value",round(rd[names(rd)=="305"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0047")
      con$addTag("raw_value",round(rd[names(rd)=="206"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0048")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0049")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0050")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0103")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0104")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0105")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0106")
      con$addTag("raw_value","1")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0107")
      con$addTag("raw_value","1")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0126")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0127")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("dysbios",close=FALSE)
     
        con$addTag("result","NaN")
        con$addTag("result_message","NaN")
        con$addTag("DI","-1")
      
     
      con$closeTag() #dysbios
      con$addTag("comment","None.")
      
        con$addTag("error",close=FALSE)
        con$addTag("sample_error","Error")
        con$closeTag() #error 
     
     
        con$addTag("error_strings",close=FALSE)
        con$addTag("sample_error","Error")
        con$closeTag() #error strings
        
     
      con$closeTag() #sample
    }
    
    con$closeTag() #samples 
 
    con
    
  })
  
  makeXml_All<-reactive({
    pd <- req(plateData())
    mhi_out <- req(mhi())
    mhi<-mhi_out$MHI
    i.qcc<-grepl("^QCC",pd$Sample)
    pd<-pd[!i.qcc,]
    mhi<-mhi[!i.qcc]
    rd<-req(norm_sig())
    rd<-qcc29.correct(rd, variant="mean")
    rd<-rd[!i.qcc,]
    colnames(rd)<-probe.numbers(colnames(rd))
    
    sort_vec<-c("203","204","205","207","307","312","314","315","316","317","209","324","327","501","701","208")
    sort_vec<-c(sort_vec,"103","304","306","310","311","313","318","321","319")
    sort_vec<-c(sort_vec,"210","323","202","201","308","322","601","500")
    sort_vec<-c(sort_vec,"502","302","326","300","100","330","320","305")
    sort_vec<-c(sort_vec,"206","331","328","325","504","329","101")
    rd<-rd[,sort_vec]
    con <- xmlOutputDOM(tag="report")
    con$addTag("version", "2")
    con$addTag("reportinfo",  close=FALSE)
    con$addTag("samplefile", sub( "\\.csv$","",input_file()$name, ignore.case=TRUE ))
    con$addTag("reportdate", Sys.Date())
    con$addTag("reporttime", substr(Sys.time(),11,19))
    con$addTag("reagentkitlot",input$kitlot)
    con$addTag("analysisdate", Sys.Date())
    con$addTag("appVersion", "7.1.0.0")
    con$closeTag()
    con$addTag("plate_error",  close=FALSE)
    con$addTag("num", "0")
    con$closeTag()
    con$addTag("samples",  close=FALSE)
    for (i in 1:length(mhi)){
      con$addTag("sample",  close=FALSE)
      con$addTag("functional_imbalance_profiles",  close=FALSE)
     
        con$addTag("profile1","Negative")
    
        con$addTag("profile2","Negative")
    
        con$addTag("profile3","Negative")
     
        con$addTag("profile4","Negative")
     
        con$addTag("profile5","Negative")
      
      
      con$closeTag() #functional profiles
      con$addTag("diversity",  close=FALSE)
      
      con$addTag("result","NaN")
      
      con$addTag("result","NaN")
      
      con$addTag("index","-1")
      con$closeTag() #diversity
      con$addTag("id",pd$Sample[i])
      con$addTag("physician","")
      con$addTag("salutation","")
      con$addTag("clinic","")
      con$addTag("addressLine1","")
      con$addTag("addressLine2","")
      con$addTag("aid","")
      con$addTag("requisition","")
      con$addTag("sampledate","")
      con$addTag("samplerecdate","")
      con$addTag("patientFirstName","")
      con$addTag("patientLastName","")
      con$addTag("dateofbirth","")
      con$addTag("personalId","")
      con$addTag("gender","")
      con$addTag("value",close=FALSE)
      con$addTag("bead","0000")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0001")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="203"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0002")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0003")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="205"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0004")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0005")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0006")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="312"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0007")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="314"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0008")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="315"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0009")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="316"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0010")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="317"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0011")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="209"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0012")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="324"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0013")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0014")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0015")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0016")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0017")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0018")
      con$addTag("raw_value","NaN")
      con$closeTag() #value 
      con$addTag("value",close=FALSE)
      con$addTag("bead","0019")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0020")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0021")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0022")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0023")
      con$addTag("raw_value","NaN")     
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0024")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="318"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0025")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0026")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0027")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="210"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0028")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0029")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="323"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0030")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="202"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0031")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="201"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0032")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0033")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0034")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0035")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0036")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0037")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0038")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="500"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0039")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0040")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="302"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0041")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0042")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0043")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0044")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0045")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="320"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0046")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="305"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0047")
      con$addTag("raw_value",round(rd[i,colnames(rd)=="206"],2))
      con$addTag("class","0")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0048")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0049")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0050")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0103")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0104")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0105")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0106")
      con$addTag("raw_value","1")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0107")
      con$addTag("raw_value","1")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0126")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("value",close=FALSE)
      con$addTag("bead","0127")
      con$addTag("raw_value","NaN")
      con$closeTag() #value
      con$addTag("dysbios",close=FALSE)
      
        con$addTag("result","NaN")
        con$addTag("result_message","NaN")
        con$addTag("DI","-1")
     
      con$closeTag() #dysbios
      con$addTag("comment","None.")
     
        con$addTag("error",close=FALSE)
        con$addTag("sample_error","Error")
        con$closeTag() #error 
      
        con$addTag("error_strings",close=FALSE)
        con$addTag("sample_error","Error")
        con$closeTag() #error strings
        
      
      con$closeTag() #sample
    }
    
    con$closeTag() #samples  
    con
    
  })  
  

  qctable <- function(qn) {
    
    pd <- req(plateData())
    mhi_out<-req(mhi()) 
    mhi<-mhi_out$MHI_Category
    pd$MHI <- sprintf( "%.0f", mhi )
    platform <- pd$Platform[1]
    
    pd2 <- pd[ grep( paste0("^",qn), pd$Sample ),  ]
    i <- grep( "UNI05|HYC01|MHI", colnames(pd2), value=TRUE )
    pd3 <- pd2[, c("Sample","Row","Col","Well",i)]
    if(dim(pd2)[1]!=0){
      # start with a logical statement:
      pass<-TRUE
      if ("HYC01" %in% colnames(pd2) ){   
        if((all(pd2[,"HYC01"]>1600) && all(pd2[,"HYC01"]<5500))){
          pass<-pass & TRUE
          pd3$Comment<-NULL
        } 
        else{
          pass<-pass & FALSE
          pd3$Comment<-"Hybridization error"
        }
      } 
      if ("UNI05" %in% colnames(pd2) && qn!="QCC30" && qn!="QCC29"){   
        if(all(pd2[,"UNI05"]>2400)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
             pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(!is.null(pd3$Comment))
          {
            pd3$Comment<-paste0(pd3$Comment,", Universal target error")
          }
          else{
            pd3$Comment<-paste0(pd3$Comment,"Universal target error")
          }
        }
      }
      if ("UNI05" %in% colnames(pd2) && qn=="QCC30"){   
        if(all(pd2[,"UNI05"]>500)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(!is.null(pd3$Comment))
          {
            pd3$Comment<-paste0(pd3$Comment,", Universal target error")
          }
          else{
            pd3$Comment<-paste0(pd3$Comment,"Universal target error")
          }
        }
      }
      if ("UNI05" %in% colnames(pd) && qn=="QCC29"){   
        if(all(pd2[,"UNI05"]>0)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(!is.null(pd3$Comment))
          {
            pd3$Comment<-paste0(pd3$Comment,", Universal target error")
          }
          else{
          pd3$Comment<-paste0(pd3$Comment,"Universal target error")
          }
        }
      }
      
    
    
      xr <- probe.data( pd2 )
      if( platform == "Lx200" ) {
       xr <- xr[, colnames(xr) %!in% lx200.missing.probes() ]
      } 
      qcc_total<-rowSums(xr, na.rm=TRUE)
      
      if (qn=="QCC30"){   
        print(qcc_total)
        if(all(as.numeric(sprintf( "%.0f",qcc_total))>90000) && all(as.numeric(sprintf( "%.0f",qcc_total))<250000)){
          
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
         if(any(as.numeric(sprintf( "%.0f",qcc_total))>250000)){
           
           if(!is.null(pd3$Comment))
           {
             pd3$Comment<-paste0(pd3$Comment,", End-labeling ctrl positive total signal above the limit")
           }
           else{
           pd3$Comment<-paste0(pd3$Comment,"End-labeling ctrl positive total signal above the limit")
           }
         }
          if(any(as.numeric(sprintf( "%.0f",qcc_total))<90000)){
           
           
            if(!is.null(pd3$Comment))
            {
              pd3$Comment<-paste0(pd3$Comment,", End-labeling ctrl positive total signal below the limit")
            }
            else{
            pd3$Comment<-paste0(pd3$Comment,"End-labeling ctrl positive total signal below the limit")
            }
          }
        }
      }
      if (qn=="QCC29"){ 
        xr <- xr[, colnames(xr) %!in% lx200.missing.probes() ]
       # xr<-xr[,colnames(xr) %!in% 'UNI05']
        qcc_total<-rowSums(xr, na.rm=TRUE)
        if(all(as.numeric(sprintf( "%.0f",qcc_total))>0) && all(as.numeric(sprintf( "%.0f",qcc_total))<10000)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(any(as.numeric(sprintf( "%.0f",qcc_total))>10000)){
            if(!is.null(pd3$Comment)){
              pd3$Comment<-paste0(pd3$Comment,", End-labeling ctrl negative total signal above the limit")
            }
            else{
            pd3$Comment<-paste0(pd3$Comment,"End-labeling ctrl negative total signal above the limit")
            }
          }
          if(any(as.numeric(sprintf( "%.0f",qcc_total))<0)){
            if(!is.null(pd3$Comment)){
            pd3$Comment<-paste0(pd3$Comment,", End-labeling ctrl negative total signal below the limit")
            }
            else{
              pd3$Comment<-paste0(pd3$Comment,"End-labeling ctrl negative total signal below the limit") 
            }
          }
        }
      }
      if (qn=="QCC23"){  
        i.qn<-grepl("^QCC23",mhi_out$SampleName)
        mhi_out_qn<-mhi_out[i.qn,]$MHI_Category
        mhi_temp<-sprintf( "%.0f", mhi_out_qn)
        if(all(na.omit(as.numeric(mhi_temp))>=5)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(!is.null(pd3$Comment)){
            pd3$Comment<-paste0(pd3$Comment,", Kit control #1 profile error")  
          }
          else{
          pd3$Comment<-paste0(pd3$Comment,"Kit control #1 profile error")
          }
        }
      }
      if (qn=="QCC33"){  
        i.qn<-grepl("^QCC33",mhi_out$SampleName)
        mhi_out_qn<-mhi_out[i.qn,]$MHI_Category
        mhi_temp<-sprintf( "%.0f", mhi_out_qn)
        if(all(na.omit(as.numeric(mhi_temp))==6)){
          pass<-pass & TRUE
          if(!is.null(pd3$Comment)){  
            pd3$Comment<-paste0(pd3$Comment,NULL)
          }
          else
          {
            pd3$Comment<-NULL
          }
        } 
        else{
          pass<-pass & FALSE
          if(!is.null(pd3$Comment)){
            pd3$Comment<-paste0(pd3$Comment,", Kit control #2 profile error")  
          }
          else{
          pd3$Comment<-paste(pd3$Comment,"Kit control #2 profile error")
          }
          }
      }
      
     pd3$Total <- sprintf( "%.0f",qcc_total)
    
     o <- order(
      pd3$Sample %!~% "^QCC30",
      pd3$Sample %!~% "^QCC29",
      pd3$Sample %!~% "^QCC23",
      pd3$Sample %!~% "^QCC33"
     )
    
     pd4 <- pd3[o,]
    
     for( v in c("Row","Col","Well") ) {
      pd4[,v] <- paste(pd4[,v])
     }
     if(pass==TRUE){
       pd4$Result<-"Pass"
     }
     else{
       pd4$Result<-"Fail"
     }
     cn <- colnames(pd4)
    
     pd5 <- foreach( i=1:ncol(pd4), .combine = cbind.data.frame ) %do% {
      v <- pd4[,i]
      d <- data.frame(v=v)
      colnames(d) <- cn[i]
      
      if( cn[i] == "UNI05" ) {
        d <- cbind.data.frame( d, "" )
        colnames(d)[2] <- "?"
      }
      
      
      d
      
    }
    
    colnames(pd5)[ colnames(pd5) == "?" ] <- ""
    pd5
    }
  }
  
  
  plateData <- reactive({
    
    bc.file <- req(input_file())
    
    x_run=gamap(  
      x       = bc.file$datapath,
      stop.at = "file"
    )
    
    
    x_run
  })
  
  countBeads <- reactive({
    
    bc.file <- req(input_file())
    
    x_count=process.csvfile(  
      bc.file$datapath,
      section="Count"
    )
    
    
    x_count
  })
  
  
  di <- reactive({
    pd <- req( plateData() )
    if(grepl("^R",input$kitlot)){
      
      pd$Platform=rep("lx200.RUOII",length(pd$Platform))
      
    }
    
    run.gamap.from.plate.data( x=pd, input, stop.at="dysbiosis")
    
  })
 
 
  
  norm_sig <- reactive({
    pd <- req( plateData() )
    if(grepl("^R",input$kitlot)){
      pd$Platform=rep("lx200.RUOII",length(pd$Platform))
    }
    
    
    run.gamap.batchcorrect.qcc29.from.plate.data( x=pd, input)
    
    
  })
  
  din <- reactive({
    pd <- req( plateData() )
    if(grepl("^R",input$kitlot)){
      pd$Platform=rep("lx200.RUOII",length(pd$Platform))
    }
    
    
    run.gamap.from.plate.data( x=pd, input)
    
    
  })
  mhi <- reactive({
    pd <- req( plateData() )
    if(grepl("^R",input$kitlot)){
      pd$Platform=rep("lx200.RUOII",length(pd$Platform))
    }
    
    
    run.mhi.from.plate.data( x=pd, input)
    
    
  })
  
  
  

  
  ## Page 1: 
  output$FileQuality<-reactive({
    
    pd <- req( plateData() )
    
    bd.count<-req( countBeads() )
    bd.c.df<-data.frame(bd.count)
    i.qcc30<-grepl("^QCC30",pd$Sample)
    i.qcc29<-grepl("^QCC29",pd$Sample)
    i.qcc<-grepl("^QCC29|^QCC30",pd$Sample)
    i.qcc23<-grepl("^QCC23",pd$Sample)
    i.qcc33<-grepl("^QCC33",pd$Sample)
   
    pd.samples<-subset_deep(pd,idx=!i.qcc)
    if(unique(bd.count$Platform) =="lx200.RUOII"){
      bd.count.t<-bd.count[,colnames(bd.count) %!in% c("Plate","Platform","Coord","Row","Col","Total.Events","File","Location","Sample","Well",lx200.missing.probes())]
      if(dim(bd.count.t[bd.count.t<50,])[1]>1){
       stop("Low beadcount for sample ",bd.count[bd.count.t<50,]$Sample[1],"\n")      
      }
    }
    if(unique(bd.count$Platform)=="magpix"){
      bd.count.t<-bd.count[,colnames(bd.count) %!in% c("Plate","Platform","Coord","Row","Col","Total.Events","File","Location","Sample","Well",lx200.missing.probes())]
      if(dim(bd.count.t[bd.count.t<20,])[1]>1){
        stop("Low beadcount for sample ",bd.count[bd.count.t<20,]$Sample[1],"\n")      
      }
    }
    
    
    if(dim(pd)[1]==0){stop(paste("No samples in file"))}
    pd.samples$Between1600and5500 <- pd.samples$HYC01 >= 1600 & pd.samples$HYC01 <= 5500
    result.hyc <- aggregate(Between1600and5500 ~ File, data = pd.samples, 
                            FUN = function(x) if (all(x)) "PASS" else "FAIL")
    pd.samples$higherThan2400 <- pd.samples$UNI05 >= 2400
    result.uni <- aggregate(higherThan2400~ File, data = pd.samples, 
                            FUN = function(x) if (all(x)) "PASS" else "FAIL")
    
     if(length(i.qcc23[i.qcc23=="TRUE"])<1){stop("Kit Control #1 not found on plate.\n")}
     if(length(i.qcc33[i.qcc33=="TRUE"])<1){stop("Kit Control #2 not found on plate.\n")}
    if(length(i.qcc29[i.qcc29=="TRUE"])<1){stop("End-labeling ctrl negative not found on plate. \n")}
    if(length(i.qcc30[i.qcc30=="TRUE"])<1){stop("End-labeling ctrl positive not found on plate. \n")}
    if(result.hyc$Between1600and5500=="FAIL"){stop(paste0("Hybridization error for ",pd.samples[pd.samples$Between1600and5500==FALSE,]$Sample,"\n"))}
    if(result.uni$higherThan2400 =="FAIL"){stop(paste0("Universal target error for ",pd.samples[pd.samples$higherThan2400==FALSE,]$Sample,"\n"))}
    
    #### CHECK FLAGS ###
    ### flag 1###########
    rd<-req(norm_sig())
    rd<-qcc29.correct(rd, variant="mean")
    probes.MHI <- c("AG1225", "IG0060", "AG0686", "AG1226", "AG0377", "AG0396", "AG1099","IG0058", "AG0638", "AG1034", "AG0703", "AG1152", "AG0581", "AG0608", "AG0620", "AG0651","IG0012", "IG0053","IG0005")
    rd.df<-as.data.frame(rd) %>% rownames_to_column("Sample")
    ###find nans:
    find.nans<-is.na(rd.df[,probes.MHI])
    if(dim(rd.df[find.nans==TRUE,])[1]>0){stop("There are NAN values in the file!")}
    mhi<-MHI(pd,start.from="file")
    rd.df$MHI_Category<-as.numeric(sprintf( "%.0f", mhi$MHI_Category))
    rd.df$TotalSignal <- rowSums(rd.df[, probes.MHI], na.rm = TRUE)
    rd.df$MaxProbeSignal <- apply(rd.df[, probes.MHI], 1, max, na.rm = TRUE)
    rd.df$MaxProbe <- apply(rd.df[, probes.MHI], 1, function(x) {
      if (all(is.na(x))) return(NA_character_)
      probes.MHI[which.max(x)]
    })
    rd.df$MaxProportion <- rd.df$MaxProbeSignal / rd.df$TotalSignal
    rd.df$UNI05<-pd$UNI05
    # Handle cases where TotalSignal is 0 (set MaxProportion to 0 to avoid NaN)
    rd.df$MaxProportion[rd.df$TotalSignal == 0] <- 0
    
    # Flag samples based on three conditions:
    # 1. Max probe contributes >= 95% of total signal
    # 2. MHI_Category >= 4 (from mhi.df)
    # 3. UNI05 >= 2400
    threshold <- 0.95
    rd.df$Flag_1 <- (rd.df$MaxProportion >= threshold) & 
      (rd.df$MHI_Category >= 4) & 
      (rd.df$UNI05 >= 2400)
    
    # Create a summary data frame with relevant columns
    result_flag1 <- rd.df[, c("Sample", "TotalSignal", "MaxProbe", "MaxProbeSignal", "MaxProportion", "UNI05", "MHI_Category", "Flag_1")]
    
    # Filter flagged samples
    flagged_samples_95per <- result_flag1[result_flag1$Flag_1, ]
    if (nrow(flagged_samples_95per) > 0) {
      
     stop("Flagged Samples (Max Probe >= 95% of Total Signal, MHI >= 4, UNI >= 2400):")
     # for (i in 1:nrow(flagged_samples_95per)) {
    #    sprintf("Sample: %s, Probe: %s, UNI05: %.1f, MHI_Category: %.0f, MaxProportion: %.3f\n",
     #               flagged_samples_95per$Sample[i],
      #              flagged_samples_95per$MaxProbe[i],
       #             flagged_samples_95per$UNI05[i],
        #            flagged_samples_95per$MHI_Category[i],
         #           flagged_samples_95per$MaxProportion[i])
      #}
    } 
    if (nrow(flagged_samples_95per) == 0) {
      paste("No samples flagged")
    }
    
    ############# flag 2###############
    
    qcc29_a_signal <- rd.df$TotalSignal[rd.df$Sample == "QCC29_A"]
    qcc29_b_signal <- rd.df$TotalSignal[rd.df$Sample == "QCC29_B"]
    if (length(qcc29_a_signal) == 0) stop("QCC29_A not found in the data.")
    if (length(qcc29_b_signal) == 0) stop("QCC29_B not found in the data.")
    
    # Sum QCC29_A and QCC29_B signals for comparison
    qcc29_signal <- qcc29_a_signal + qcc29_b_signal
    
    # Flag 2: MHI_Category >= 4, UNI05 >= 2400, TotalSignal <= QCC29_A + QCC29_B
    rd.df$Flag_2 <- (rd.df$MHI_Category >= 4) & 
      (rd.df$UNI05 >= 2400) & 
      (rd.df$TotalSignal <= qcc29_signal)
    
    # Update summary data frame to include both Flag1 and Flag2
    result_flag <- rd.df[, c("Sample", "TotalSignal", "MaxProbe", "MaxProbeSignal", "MaxProportion", "UNI05", "MHI_Category", "Flag_1", "Flag_2")]
    
    # Filter flagged samples for Flag2
    flagged_samples_flag2 <- result_flag[result_flag$Flag_2, ]
    if (nrow(flagged_samples_flag2) > 0) {
      print("Flagged Samples for Flag2 (MHI_Category >= 4, UNI >= 2400, Total Signal <= QCC29_A + QCC29_B):")
      for (i in 1:nrow(flagged_samples_flag2)) {
        sprintf("Sample: %s, UNI05: %.1f, MHI_Category: %.0f, TotalSignal: %.1f (QCC29_A + QCC29_B: %.1f)\n",
                    flagged_samples_flag2$Sample[i],
                    flagged_samples_flag2$UNI05[i],
                    flagged_samples_flag2$MHI_Category[i],
                    flagged_samples_flag2$TotalSignal[i],
                    qcc29_signal)
      }
    } else {
      paste("No samples flagged")
    }
    
  })
  

  
  
  
  output$downloadResults3 <- downloadHandler(
    
    filename = function() {
      #sub( "\\.csv$", ".xml", input_file()$name, ignore.case=TRUE )
      paste0(input$sample_xml,".xml")
    },
    
    content = function(file) {
      showModal(modalDialog("Downloading...",size="s",footer=modalButton("Dismiss"),easyClose=FALSE,fade=FALSE))
      on.exit(removeModal())
      if (input$sample_xml!="All"){
        con<-req(makeXml())
      }
      else{
        con<-req(makeXml_All())
      }
      saveXML(con$value(), file, prefix=NULL)
      
      #doc<-req(makeXml2())
      #write_xml(doc, file = file, options =c("format", "no_declaration"))
      #cat(paste0(readLines(file), collapse = "\n"))
    }
    
  )
  observeEvent( input_file(), {
    pd<-req(plateData())
    i.qcc<-grepl("^QCC",pd$Sample)
    pd<-pd[!i.qcc,]
    updateSelectInput( session, "sample_xml",choices=c("All",as.list(pd$Sample)))
  })
  
  
  observeEvent( input$bc_file, {
    
    f <- input$bc_file$name
    
    if( is.character(f) && length(f) > 0 ) {
      try( {
        kl <- kitlot.from.filename(f)
        if(!is.na(kl)) {
          updateSelectInput( session, "kitlot", selected=kl )
        }
      }, silent=TRUE )
    }
    
  })
  
  observeEvent( input_file(), {
    if( is.null(input_file()) ) {
      shinyjs::hideElement( id="download-button-column3" )
    } else {
      shinyjs::showElement( id="download-button-column3" )
      shinyjs::showElement( id="show-sample-download" )
      
      
    }
  })
  # PAGE 2
  ## Page 2: QC tables
  
  output$qcTableQCC30 <- renderTable(qctable("QCC30"), digits=1)
  output$qcTableQCC29 <- renderTable(qctable("QCC29"), digits=1)
  output$qcTableQCC33 <- renderTable(qctable("QCC33"), digits=1)
  output$qcTableQCC23 <- renderTable(qctable("QCC23"), digits=1)
  
  
  
})
