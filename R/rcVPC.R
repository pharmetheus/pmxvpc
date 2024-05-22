#' reference corrected Visual Predictive Check (rcVPC)
#' @details This function creates a reference corrected Visual Predictive Check (rcVPC)
#' @title refcorrect
#' @param o tidyvpc object
#' @param refdata simulated reference data
#' @param log logical indicating whether DV was modeled in logarithimic scale
#' @param ... Other arguments to include
#' @return Updates \code{tidyvpcobj} with required information to performing Reference correction which include \code{cor} logical indicating whether
#'   corrected VPC is to be performed, \code{cor.log} logical indicating whether the DV is on a log-scale.
#' @examples 
#' require(magrittr)
#' 
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#' ref_data <- ref_data[MDV == 0]
#' 
#'   vpc <- observed(obs_data, x=TIME, y=DV) %>%
#'        simulated(sim_data, y=DV) %>%
#'        refcorrect(refdata=ref_data) %>%
#'        binning(bin = NTIME) %>%
#'        vpcstats()
#'        
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
# Function to calculate rpvcDV and rpvcDVobs for DV:
refcorrect <- function(o, ...) UseMethod("refcorrect")

#' @rdname refcorrect
#' @export
refcorrect.tidyvpcobj <- function(o,
                                  refdata,
                                  simdata=o$simdata,
                                  log=o$lnDV,
                                   ...) {

  if (!is.null(o$vpc.method)) {
    stop("refcorrect() should be used before binning()")
  }
  # Read observed DV
  obsDV<-rep(o$obs$y,max(o$sim$repl))

# Read PRED and simulated DV:
 sim1<-simdata %>% 
  dplyr::mutate(ODV = obsDV,
                SDV = o$sim$y,
               NREF = REP * 10000 + REF)

# Read simulated DVref & PREDref:
sim2<-refdata %>% 
  dplyr::mutate(NREF   = REP * 10000 + REF,
                PREDref= PRED,
                DVref  = DV) %>% 
  dplyr::select(NREF,PREDref,DVref) 
 
 merged_data <- merge(sim1, sim2, by = "NREF")

 ## Calculate prediction corrected DV and ODV:
 if (log) {
   merged_data<-merged_data %>% 
   dplyr::mutate(lnDVref    = DVref,
                 rpcDV      = SDV + (PREDref - PRED),
                 lnrpcDV    = rpcDV,
                 rpcDVobs   = ODV + (PREDref - PRED),
                 lnrpcDVobs = rpcDVobs)
 } else {
   merged_data<-merged_data %>% 
   dplyr::mutate(lnDVref    = log_protected(DVref),
                 rpcDV      = SDV * (PREDref / PRED),
                 lnrpcDV    = log(rpcDV),
                 rpcDVobs   = ODV * (PREDref / PRED),
                 lnrpcDVobs = log(rpcDVobs))
 }
 
## Calculate SD of DV, DVref
 merged_data<-dplyr::left_join(merged_data,sdX(merged_data,"lnrpcDV", 
                                        by = "REF"),by = "REF")%>% rename("SDlnrpcDV" = "SD")
 merged_data<-dplyr::left_join(merged_data,sdX(merged_data,"lnDVref", 
                                        by = "REF"),by = "REF")%>% rename("SDlnDVref" = "SD")
  
  ## Calculate rpvc for DV, ODV:
  if (log) {
    merged_data<-merged_data %>% 
      dplyr::mutate(rpvcDV     = PREDref + (lnrpcDV - PREDref) * (SDlnDVref / SDlnrpcDV),
                    rpvcDVobs  = PREDref + (lnrpcDVobs - PREDref) * (SDlnDVref /SDlnrpcDV))
  } else {
    merged_data<-merged_data %>% 
      dplyr::mutate(rpvcDV     = exp(log(PREDref) + (lnrpcDV - log(PREDref)) * (SDlnDVref / SDlnrpcDV)),
                    rpvcDVobs  = exp(log(PREDref) + (lnrpcDVobs - log(PREDref)) * (SDlnDVref /SDlnrpcDV)))
  }
  
    o$obs[, ypc := merged_data$rpvcDVobs[merged_data$REP==1]]
    o$sim[, ypc := merged_data$rpvcDV]
    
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

#' @rdname norefcorrect
#' @export
norefcorrect.tidyvpcobj <- function(o,
                                     ...) {
  
  update(o, cor=FALSE)
}

#' reference corrected Visual Predictive Check (rcVPC) for the change from baseline
#' @details This function creates a reference corrected Visual Predictive Check (rcVPC) for the change from baseline.
#' @title refcorrectCFB
#' @param o tidyvpc object
#' @param lb lower bound for the change from baseline, e.g., -100.
#' @param CFB variable name for the change from baseline data item, it should be the same name across the following three input data
#' @param refdata the simulated reference data
#' @param PCFB_refdata change from baseline prediction for the simulated reference data
#' @param PCF_simdata  change from baseline prediction for the simulated data
#' @param ... Other arguments to include
#' @return Updates \code{tidyvpcobj} with required information to performing Reference correction which include \code{cor} logical indicating whether
#'   corrected VPC is to be performed.
#' @examples 
#' require(magrittr)
#' 
#' obs_data    <- obs_data[MDV == 0]
#' sim_data    <- sim_data[MDV == 0]
#' PCFB_sdata  <- PCFB_sim_data[MDV == 0]
#' ref_data    <- ref_data[MDV == 0]
#' PCFB_rdata  <- PCFB_ref_data[MDV == 0]
#' 
#' rcVPC <- observed(odata, x = CP, yobs = CODV) %>% 
#'  simulated(sdata, ysim = CDV) %>%
#'  refcorrectCFB(lb           = -1,
#'                CFB          = CDV,
#'                PCFB_simdata = PCFB_sdata,
#'                refdata      = ref_data,
#'                PCFB_refdata = PCFB_rdata) %>% 
#'  binning(bin = "centers", centers = c(-Inf,0.01,25,50,75,100,150,Inf)) %>%
#'  vpcstats(qpred = c(0.1, 0.5, 0.9))
#'        
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
# Function to calculate rpvcDV and rpvcDVobs for Change from baseline (only on normal scale):
refcorrectCFB <- function(o, ...) UseMethod("refcorrectCFB")

#' @rdname refcorrectCFB
#' @export
refcorrectCFB.tidyvpcobj <- function(o,
                                     CFB,
                                     lb=-1,
                                     PCFB_simdata,
                                     refdata,
                                     PCFB_refdata,
                                     simdata=o$simdata,
                                     ...) {
  
  if (!is.null(o$vpc.method)){
    stop("refcorrectCFB() should be used before binning()")
  }

  CFB<-rlang::enquo(CFB)
  # Read observed CFB
  obsCFB<-rep(o$obs$y,max(o$sim$repl))
  # Read simulated CFB:
  sim1<-simdata %>% 
  dplyr::mutate(oCFB = obsCFB,
                sCFB = o$sim$y,
                NREF = REP * 10000 + REF)
  # Read PRED of CFB:
  sim2<-PCFB_simdata %>% 
    dplyr::mutate(NREF    = REP * 10000 + REF,
                  PREDCFB = !!CFB) %>% 
    dplyr::mutate(PREDCFB = ifelse(PREDCFB==0,0.00001, PREDCFB)) %>% 
    dplyr::select(NREF,PREDCFB)
  # Read simulated CFBref:
  sim3<-refdata %>% 
    dplyr::mutate(NREF    = REP * 10000 + REF,
                  PREDref = PRED,
                  DVref   = DV,
                  CFBref  = !!CFB) %>% 
    dplyr::select(NREF,PREDref,DVref,CFBref) 
  # Read PRED of CFBref:
  sim4<-PCFB_refdata %>%
    dplyr::mutate(NREF= REP * 10000 + REF,
                  PREDrefCFB= !!CFB) %>%  
    dplyr::mutate(PREDrefCFB= ifelse( PREDrefCFB==0,0.00001, PREDrefCFB)) %>% 
    dplyr::select(NREF,PREDrefCFB)
  
  merged_data <- merge(merge(sim1, sim2, by = "NREF"), 
                       merge(sim4, sim3, by = "NREF"),
                       by = "NREF") 

  ## Calculate prediction corrected CFB and OCFB:
    merged_data<-merged_data %>% 
      dplyr::mutate(lnCFBref   = log(CFBref - lb),
                    rpcCFB     = lb + (sCFB - lb) * ((PREDrefCFB - lb)  /  (PREDCFB - lb)),
                    lnrpcCFB   = log(rpcCFB - lb),
                    rpcCFBobs  = lb + (oCFB - lb) * ((PREDrefCFB - lb)  / (PREDCFB - lb)),
                    lnrpcCFBobs= log(rpcCFBobs - lb))
  
## Calculate SD of CFB, CFBref:

  merged_data<-dplyr::left_join(merged_data,sdX(merged_data,"lnrpcCFB", 
                                         by = "REF"),by = "REF")%>% rename("SDlnrpcCFB" = "SD")
  merged_data<-dplyr::left_join(merged_data,sdX(merged_data,"lnCFBref", 
                                         by = "REF"),by = "REF")%>% rename("SDlnCFBref" = "SD")
  
## Calculate rpvc for DV, ODV, CFB, OCFB:
    merged_data<-merged_data %>% 
      dplyr::mutate(SDr         = ifelse(SDlnrpcCFB==SDlnCFBref,1,(SDlnCFBref/SDlnrpcCFB))) %>% 
      dplyr:: mutate(rpvcCFB    = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFB-log(PREDrefCFB - lb)) * SDr),
                     rpvcCFBobs = lb + exp( log(PREDrefCFB - lb) + (lnrpcCFBobs-log(PREDrefCFB - lb)) * SDr))
  
  o$obs[, ypc := merged_data$rpvcCFBobs[merged_data$REP==1]]
  o$sim[, ypc := merged_data$rpvcCFB]
  update(o, cor=TRUE, cortype="Reference", cor.log=log)
}


#' No ref correction for Visual Predictive Check (VPC) for the change from baseline.
#' 
#' Optional function to use indicating no ref correction for the change from baseline. 
#' 
#' @title norefcorrectCFB
#' @param o tidyvpcobj
#' @param ... other arguments to include
#' @export
norefcorrectCFB <- function(o, ...) UseMethod("norefcorrectCFB")

#' @rdname norefcorrectCFB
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
