## debug script
xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")
patient_ids <- c("X-1004","X-1008","X-1156")
pidx <- 2
xeva_sub <- subsetXeva(xeva, ids = 'paclitaxel', id.name="drug") %>%
  subsetXeva(., ids = patient_ids, id.name="patient.id")

plt <- ggplot(df, aes_string(x = "time", y = "mean", color = "exp.type"))

Xeva::plotPDX(xeva_sub, drug = 'paclitaxel', 
              vol.normal = FALSE, model.id = NULL,
              major.line.size = 1, patient.id =patient_ids[pidx],
              control.name = 'untreated',
              max.time = 60, 
              SE.plot = "ribbon", title = patient_ids[pidx])

time_unified <- seq(0, 60, by=2)
dat <- getExperiment(object=xeva_sub, patient.id=patient_ids[pidx],
                     drug='paclitaxel', control.name='untreated')$batch

feats <- .getMetrics(dat, break.size=10, time_unified=time_unified, window_size=3)


time_breaks <- .getTimepoints(dat, break.size=10, 
                              time_unified = time_unified)
dat2 <- .getInterpolation(dat, time_unified)  %>%
  .normalizeVolume %>%
  .fitSpline(., spar=0.4)

.forceXevaPlot(dat2)






#--- a) AUC / ABC ----
# piecewise metrics - Trx vs Ctrl lines
.getABC(datx=dat2, xcols='x1')
abc_breaks <- .piecewise(.getABC, dat2=dat2, xcols='x1',
                         time_breaks=time_breaks)
abc_breaks_ctrl <- .piecewise(.getABC, dat2=dat2, xcols='x2',
                              time_breaks=time_breaks)
abc_breaks_trx <- .piecewise(.getABC, dat2=dat2, xcols=c('x1','x2'),
                             time_breaks=time_breaks)

#--- b) Trx Slope ----
window_size=4
slope_breaks_trx <- .piecewise(.get_slope, dat2=dat2, 
                               time_breaks=time_breaks, 
                               xcols = "x2",
                               window_size=window_size, 
                               retmean=T) %>% cumsum
slope_overall_trx <- .get_slope(dat2, xcols = "x2",
                                window_size=window_size, 
                                retmean=T)



#--- c) Trx-Ctrl Delta Slope ----
window_size=4
dslope_breaks <- .piecewise(.getDeltaSlope, dat2=dat2, 
                            time_breaks=time_breaks, 
                            comp_metric='fc',
                            window_size=window_size) %>% cumsum
dslope_overall <- .getDeltaSlope(datx=dat2, window_size=window_size, 
                                 comp_metric='fc', rolling_window = T)


#--- d) Trx Curvature ----
rapid_curv <- .get_second_der(dat2, xcols='x2')
#--- e) mRECIST features ----
vc_full <- .getmRecistMetrics(dat2)
#--- f) nadir features ----
baseline_nadir <- .getNadirMetrics(dat2)

