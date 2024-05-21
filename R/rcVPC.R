#' reference corrected Visual Predictive Check (rcVPC)
#' 
#' 
#' @title refcorrect
#' @param o tidyvpc object
#' @param pred prediction variable in observed data 
#' @param data observed data supplied in \code{observed()} function
#' @param ... Other arguments to include
#' @param log logical indicating whether DV was modeled in logarithimic scale
#' @return Updates \code{tidyvpcobj} with required information to performing prediction correction which include \code{predcor} logical indicating whether
#'   prediction corrected VPC is to be performed, \code{predcor.log} logical indicating whether the DV is on a log-scale, and the \code{pred} prediction
#'   column from the original data.
#' @examples 
#' require(magrittr)
#' 
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#' 
#'  # Add PRED variable to observed data from first replicate of 
#'  # simulated data
#'  
#' obs_data$PRED <- sim_data[REP == 1, PRED]
#' 
#'   vpc <- observed(obs_data, x=TIME, y=DV) %>%
#'        simulated(sim_data, y=DV) %>%
#'        binning(bin = NTIME) %>%
#'        predcorrect(pred=PRED) %>%
#'        vpcstats()
#'        
#'  \donttest{    
#'  # For binless loess prediction corrected, use predcorrect() before 
#'  # binless() and set loess.ypc = TRUE
#'  
#'   vpc <- observed(obs_data, x=TIME, y=DV) %>%
#'        simulated(sim_data, y=DV) %>%
#'        predcorrect(pred=PRED) %>%
#'        binless(loess.ypc = TRUE) %>%
#'        vpcstats()
#'        }
#'        
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export

# Function to calculate rpvcDV and rpvcDVobs for DV:
refcorrect <- function(o, ...) UseMethod("refcorrect")

#' @rdname predcorrect
#' @export
refcorrect.tidyvpcobj <- function(o,
                                  refdata,
                                  simdata=o$simdata,
                                  lnDV=o$lnDV,
                                   ...) {

  if (!is.null(o$vpc.method)) {
    stop("refcorrect() should be used before binning()")
  }
  # Read observed DV
  obsDV<-rep(o$obs$y,max(o$sim$repl))

# Read PRED and simulated DV:
 sim1<-simdata %>% 
   mutate(ODV = obsDV,
          SDV = o$sim$y,
          NREF = REP * 10000 + REF)

# Read simulated DVref & PREDref:
sim2<-refdata %>% 
   mutate(NREF   = REP * 10000 + REF,
          PREDref= PRED,
          DVref  = DV) %>% 
   select(NREF,PREDref,DVref) 
 
 merged_data <- merge(sim1, sim2, by = "NREF")

 ## Calculate prediction corrected DV and ODV:
 if (lnDV) {
   merged_data<-merged_data %>% 
     mutate(lnDVref    = DVref,
            rpcDV      = SDV + (PREDref - PRED),
            lnrpcDV    = rpcDV,
            rpcDVobs   = ODV + (PREDref - PRED),
            lnrpcDVobs = rpcDVobs)
 } else {
   merged_data<-merged_data %>% 
     mutate(lnDVref    = log_protected(DVref),
            rpcDV      = SDV * (PREDref / PRED),
            lnrpcDV    = log(rpcDV),
            rpcDVobs   = ODV * (PREDref / PRED),
            lnrpcDVobs = log(rpcDVobs))
 }
 
## Calculate SD of DV, DVref
 merged_data<-left_join(merged_data,sdX(merged_data,"lnrpcDV", 
                                        by = "REF"),by = "REF")%>% rename("SDlnrpcDV" = "SD")
 merged_data<-left_join(merged_data,sdX(merged_data,"lnDVref", 
                                        by = "REF"),by = "REF")%>% rename("SDlnDVref" = "SD")
  
  ## Calculate rpvc for DV, ODV:
  if (lnDV) {
    merged_data<-merged_data %>% 
      mutate(rpvcDV     = PREDref + (lnrpcDV - PREDref) * (SDlnDVref / SDlnrpcDV),
             rpvcDVobs  = PREDref + (lnrpcDVobs - PREDref) * (SDlnDVref /SDlnrpcDV))
  } else {
    merged_data<-merged_data %>% 
      mutate(rpvcDV     = exp(log(PREDref) + (lnrpcDV - log(PREDref)) * (SDlnDVref / SDlnrpcDV)),
             rpvcDVobs  = exp(log(PREDref) + (lnrpcDVobs - log(PREDref)) * (SDlnDVref /SDlnrpcDV)))
  }
  
    o$obs[, ypc := merged_data$rpvcDVobs[merged_data$REP==1]]
    o$sim[, ypc := merged_data$rpvcDV]
    o$refdata<- refdata
  update(o, cor=TRUE, cortype="Reference", cor.log=log)
}


#' No ref correction for Visual Predictive Check (VPC)
#' 
#' Optional function to use indicating no ref correction for VPC. 
#' 
#' @title norefcorrect
#' @param o tidyvpcobj
#' @param ... other arguments to include
#' @export
norefcorrect <- function(o, ...) UseMethod("norefcorrect")

#' @rdname nopredcorrect
#' @export
norefcorrect.tidyvpcobj <- function(o,
                                     ...) {
  
  update(o, cor=FALSE)
}


# Function to calculate rpvcDV and rpvcDVobs for Change from baseline (only on normal scale):
refcorrectCFB <- function(o, ...) UseMethod("refcorrectCFB")

#' @rdname predcorrect
#' @export
refcorrectCFB.tidyvpcobj <- function(o,
                                     CFB,
                                     lb=-1,
                                     PCFB_sdata,
                                     refdata,
                                     PCFB_refdata,
                                     simdata=o$simdata,
                                     ...) {
  
  if (!is.null(o$vpc.method)){
    stop("refcorrectCFB() should be used before binning()")
  }

  CFB<-enquo(CFB)
  # Read observed CFB
  obsCFB<-rep(o$obs$y,max(o$sim$repl))
  # Read simulated CFB:
  sim1<-simdata %>% 
    mutate(oCFB = obsCFB,
           sCFB = o$sim$y,
           NREF = REP * 10000 + REF)
  # Read PRED of CFB:
  sim2<-PCFB_sdata %>% 
    mutate(NREF    = REP * 10000 + REF,
           PREDCFB = !!CFB) %>%  #Protect against devision with 0 later
    mutate(PREDCFB = ifelse(PREDCFB==0,0.00001, PREDCFB)) %>% 
    select(NREF,PREDCFB)
  # Read simulated CFBref:
  sim3<-refdata %>% 
    mutate(NREF    = REP * 10000 + REF,
           PREDref = PRED,
           DVref   = DV,
           CFBref  = !!CFB) %>% 
    select(NREF,PREDref,DVref,CFBref) 
  # Read PRED of CFBref:
  sim4<-PCFB_refdata %>%
    mutate(NREF= REP * 10000 + REF,
           PREDrefCFB= !!CFB) %>%  #Protect against devision with 0 later
    mutate(PREDrefCFB= ifelse( PREDrefCFB==0,0.00001, PREDrefCFB)) %>% 
    select(NREF,PREDrefCFB)
  
  merged_data <- merge(merge(sim1, sim2, by = "NREF"), 
                       merge(sim4, sim3, by = "NREF"),
                       by = "NREF") 

  ## Calculate prediction corrected CFB and OCFB:
    merged_data<-merged_data %>% 
      mutate(lnCFBref   = log(CFBref - lb),
             rpcCFB     = lb + (sCFB - lb) * ((PREDrefCFB - lb)  /  (PREDCFB - lb)),
             lnrpcCFB   = log(rpcCFB - lb),
             rpcCFBobs  = lb + (oCFB - lb) * ((PREDrefCFB - lb)  / (PREDCFB - lb)),
             lnrpcCFBobs= log(rpcCFBobs - lb))
  
## Calculate SD of CFB, CFBref:

  merged_data<-left_join(merged_data,sdX(merged_data,"lnrpcCFB", 
                                         by = "REF"),by = "REF")%>% rename("SDlnrpcCFB" = "SD")
  merged_data<-left_join(merged_data,sdX(merged_data,"lnCFBref", 
                                         by = "REF"),by = "REF")%>% rename("SDlnCFBref" = "SD")
  
## Calculate rpvc for DV, ODV, CFB, OCFB:
    merged_data<-merged_data %>% 
      mutate(SDr        = ifelse(SDlnrpcCFB==SDlnCFBref,1,(SDlnCFBref/SDlnrpcCFB))) %>% 
      mutate(rpvcCFB    = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFB-log(PREDrefCFB - lb)) * SDr),
             rpvcCFBobs = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFBobs-log(PREDrefCFB - lb)) * SDr))
  
  o$obs[, ypc := merged_data$rpvcCFBobs[merged_data$REP==1]]
  o$sim[, ypc := merged_data$rpvcCFB]
  o$refdata<- refdata
  update(o, cor=TRUE, cortype="Reference", cor.log=log)
}


#' No ref correction for Visual Predictive Check (VPC)
#' 
#' Optional function to use indicating no ref correction for VPC. 
#' 
#' @title norefcorrect
#' @param o tidyvpcobj
#' @param ... other arguments to include
#' @export
norefcorrectCFB <- function(o, ...) UseMethod("norefcorrectCFB")

#' @rdname nopredcorrect
#' @export
norefcorrectCFB.tidyvpcobj <- function(o,
                                    ...) {
  
  update(o, cor=FALSE)
}


# Function to calculate SD for dependent variables at each independent variable bin:
sdX  <- function(data=data, y = y, by=x) {
  data %>%
    group_by(.dots = by) %>%
    summarise_(
      SD    = interp(~sd(v), v=as.name(y)))
}
# Function to calculate logarithm with protection against negative numbers:
log_protected <- function(x) {
  ifelse(x < 0.01, log(0.01), log(x))
}
