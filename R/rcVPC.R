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
# Read observed DV
  obsDV<-o$data %>% 
    filter(MDV==0) %>% 
    pull(DV) %>% 
    rep(max(o$sim$repl))

# Read PRED and simulated DV:
 sim1<-simdata %>% 
   filter(MDV==0) %>% 
   mutate(ODV= obsDV,
         NREF= REP * 1000 + REF)

# Read simulated DVref & PREDref:
sim2<-refdata %>% 
  filter(MDV==0) %>%   
  arrange(REP,REF) %>% 
   mutate(NREF= REP * 1000 + REF,
          PREDref=PRED,
          DVref=DV) %>% 
   select(NREF,PREDref,DVref) 
 
 merged_data <- merge(sim1, sim2, by = "NREF")

 ## Calculate prediction corrected DV and ODV:
 if (lnDV) {
   merged_data<-merged_data %>% 
     mutate(lnDVref    = DVref,
            rpcDV      = DV + (PREDref - PRED),
            lnrpcDV    = rpcDV,
            rpcDVobs   = ODV + (PREDref - PRED),
            lnrpcDVobs = rpcDVobs)
 } else {
   merged_data<-merged_data %>% 
     mutate(lnDVref    = log_protected(DVref),
            rpcDV      = DV * (PREDref / PRED),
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
  
    o$obs[, yrc := merged_data$rpvcDVobs[merged_data$REP==1]]
    o$sim[, yrc := merged_data$rpvcDV]
  
  update(o, refcor=TRUE, refcor.log=log)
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
  
  update(o, refcor=FALSE)
}


# Function to calculate rpvcDV and rpvcDVobs for Change from baseline (only on normal scale):
refcorrectCFB <- function(o, ...) UseMethod("refcorrectCFB")

#' @rdname predcorrect
#' @export
refcorrectCFB.tidyvpcobj <- function(o,
                                     OCFB,
                                     CFB,
                                     lb=-1,
                                     sdata_PCFB,
                                     refdata,
                                     refdata_PCFB,
                                     simdata=o$simdata,
                                     ...) {
  
 
  if (missing(OCFB)) {
    OCFB <- o$OCFB
  } else {
    OCFB <- rlang::eval_tidy(rlang::enquo(OCFB), simdata)
  }
  if (is.null(OCFB)) {
    stop("No observed change from baseline data item specified")
  }
  
  
  if (missing(CFB)) {
    CFB <- o$CFB
  } else {
    CFB <- rlang::eval_tidy(rlang::enquo(CFB), simdata)
  }
  if (is.null(CFB)) {
    stop("No simulated change from baseline data item specified")
  }
  # Read observed DV
  obsDV<-o$data %>% 
    filter(MDV==0) %>% 
    pull(DV) %>% 
    rep(max(o$sim$repl))
  # Read PRED and simulated DV:
  sim1<-simdata %>% 
    filter(MDV==0) %>% 
    mutate(ODV=obsDV,
           NREF= REP * 1000 + REF)
  # Read PRED of CFB:
  sim2<-sdata_PCFB %>% 
    filter(MDV==0) %>% 
    mutate(NREF= REP * 1000 + REF,
           CFB=ifelse(CFB==0,0.00001, CFB)) %>%  #Protect against devision with 0 later
    rename(PREDCFB=CFB) %>% 
    select(NREF,PREDCFB)
  # Read simulated DVref & PREDref:
  sim3<-refdata %>% 
    filter(MDV==0) %>%
    arrange(REP,REF) %>% 
    mutate(NREF= REP * 1000 + REF,
           PREDref=PRED,
           DVref=DV,
           CFBref=CFB) %>% 
    select(NREF,PREDref,DVref,CFBref) 
  # Read PRED of CFBref:
  sim4<-refdata_PCFB %>%
  filter(MDV==0) %>% 
    mutate(NREF= REP * 1000 + REF,
           CFB=ifelse( CFB==0,0.00001, CFB)) %>%  #Protect against devision with 0 later
    rename(PREDrefCFB= CFB) %>% 
    select(NREF,PREDrefCFB)
  
  merged_data <- merge(merge(sim1, sim2, by = "NREF"), 
                       merge(sim4, sim3, by = "NREF"),
                       by = "NREF") 

## Calculate prediction corrected DV and ODV:
    merged_data<-merged_data %>% 
      mutate(lnDVref    = log_protected(DVref),
             lnCFBref   = log(CFBref - lb),
             rpcDV      = DV * (PREDref / PRED),
             lnrpcDV    = log(rpcDV),
             rpcDVobs   = ODV * (PREDref / PRED),
             lnrpcDVobs = log(rpcDVobs),
## Calculate prediction corrected CFB and OCFB:
             rpcCFB     = lb + (CFB - lb) * ((PREDrefCFB - lb)  /  (PREDCFB - lb)),
             lnrpcCFB   = log(rpcCFB - lb),
             rpcCFBobs  = lb + (OCFB - lb) * ((PREDrefCFB - lb)  / (PREDCFB - lb)),
             lnrpcCFBobs= log(rpcCFBobs - lb))
  
## Calculate SD of DV, DVref, CFB, CFBref:
  merged_data<-left_join(merged_data,sdX(merged_data,"lnrpcDV", 
                                         by = "REF"),by = "REF")%>% rename("SDlnrpcDV" = "SD")
  merged_data<-left_join(merged_data,sdX(merged_data,"lnDVref", 
                                         by = "REF"),by = "REF")%>% rename("SDlnDVref" = "SD")
  merged_data<-left_join(merged_data,sdX(merged_data,"lnrpcCFB", 
                                         by = "REF"),by = "REF")%>% rename("SDlnrpcCFB" = "SD")
  merged_data<-left_join(merged_data,sdX(merged_data,"lnCFBref", 
                                         by = "REF"),by = "REF")%>% rename("SDlnCFBref" = "SD")
  
## Calculate rpvc for DV, ODV, CFB, OCFB:
    merged_data<-merged_data %>% 
      mutate(SDr        = ifelse(SDlnrpcCFB==SDlnCFBref,1,(SDlnCFBref/SDlnrpcCFB))) %>% 
      mutate(rpvcDV     = exp(log(PREDref) + (lnrpcDV - log(PREDref)) * (SDlnDVref / SDlnrpcDV)),
             rpvcDVobs  = exp(log(PREDref) + (lnrpcDVobs - log(PREDref)) * (SDlnDVref /SDlnrpcDV)),
             rpvcCFB    = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFB-log(PREDrefCFB - lb)) * SDr),
             rpvcCFBobs = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFBobs-log(PREDrefCFB - lb)) * SDr))
  
  o$obs[, yrc := merged_data$rpvcCFBobs[merged_data$REP==1]]
  o$sim[, yrc := merged_data$rpvcCFB]
  
  update(o, refcor=TRUE, refcor.log=log)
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
  
  update(o, refcor=FALSE)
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
