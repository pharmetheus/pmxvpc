
test_that("refcorrect vpcstats is correct", {
  
  finalRun          <- 1
  finalVPCRun       <- 2
  finalrefVPCRun    <- 3
  modDevDir         <- system.file("extdata","rcVPC", package="pmxvpc")
  FactorsColorsDir  <- modDevDir 
  FactorsColorsFile <- "FactorsColors.csv"
  # Col names
  Cnames=c("REP","REF","STUDY","ID","TIME","TYPE","DOSE","AMT",
           "ADDL","II","MDV","DV", "PRED","WTE","CP","CSS","CDV")
  
  ### Read observed data 
  finalGOFdata <- pmxdata::gof_data(skip = 0,
                                    runno= finalRun,
                                    modDevDir= modDevDir,
                                    fileType= "xptab",
                                    asCsv = T,
                                    factorFilename = file.path(FactorsColorsDir,
                                                               FactorsColorsFile))
  
  odata <- pmxdata::plot_data(finalGOFdata, addFactors = TRUE) %>% filter(TYPE==1)
  
  ### Read simulation data 
  finalSIMdata <- pmxdata::sim_obj(runno          = finalVPCRun,
                                   modDevDir      = modDevDir,
                                   fileType       = "vpctab",
                                   asCsv          = T,
                                   factorFilename = file.path(FactorsColorsDir,
                                                              FactorsColorsFile))
  
  sdata <- pmxdata::sim_data(finalSIMdata,
                             header = F,
                             headerNames = Cnames,
                             addFactors = TRUE)
  
  sdata <- sdata %>% filter(TYPE==1) 
  
  ### Read simulated reference data
  finalrefSIMdata <- pmxdata::sim_obj(runno          = finalrefVPCRun,
                                      modDevDir      = modDevDir,
                                      fileType       = "vpctab",
                                      asCsv          = TRUE,
                                      factorFilename = file.path(FactorsColorsDir,
                                                                 FactorsColorsFile))
  
  refdata <- pmxdata::sim_data(finalrefSIMdata,
                               header = F,
                               headerNames = Cnames,
                               addFactors = TRUE)
  
  refdata <- refdata %>% filter(TYPE==1) 
  
  rcVPC <- observed(odata, x = TIME, yobs = DV) %>% 
    simulated(sdata, ysim = DV) %>%
    refcorrect(refdata = refdata, 
               yref=DV, 
               xref=TIME, 
               ypred=PRED) %>% 
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  location=system.file("extdata/rcVPC/", "rcVPC_stats.csv", package = "pmxvpc")
  
  stats <- fread(location)
  stats <- fread(location, colClasses = c(qname = "factor"))
  stats$bin <- as.factor(stats$bin)
  setkeyv(stats, c( "xbin"))
  
  #Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(rcVPC$stats, stats), TRUE)
  
})
