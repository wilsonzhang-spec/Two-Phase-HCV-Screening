# Can be run independently from the completed output directory.
result_dir <- Sys.getenv("RESULT_DIR", "outputs")
figure_dir <- Sys.getenv("FIGURE_DIR", file.path(result_dir,"figures"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
read_result <- function(nm) read.csv(file.path(result_dir, paste0(nm,".csv")),
                                     stringsAsFactors = FALSE)
blue <- "#245B78"
orange <- "#BD6A35"
grey <- "#B9C5CC"
cohorts <- c("test","temporal")
cohort_titles <- c("Held-out test", "Simulated temporal cohort")
with_png <- function(name, fun, width = 1800, height = 1150) {
  png(file.path(figure_dir,paste0(name,".png")), width = width, height = height, res = 180)
  on.exit(dev.off(), add = TRUE)
  fun()
}

s <- read_result("cv_selection")
with_png("candidate_selection", function() {
  par(mar=c(5,5,3,1), las=1)
  p <- s[s$eligible,]
  plot(p$specificity, p$sensitivity, pch=ifelse(p$marker_count==1,16,17),
       col=ifelse(p$marker_count==1,blue,orange), xlim=c(0,1), ylim=c(0,1),
       xlab="Pooled OOF specificity", ylab="Pooled OOF sensitivity",
       main="Development cross-validation")
  points(p$specificity[p$selected],p$sensitivity[p$selected],pch=21,cex=2,bg=NA,lwd=2)
  legend("bottomleft",c("One additional marker","Two additional markers","Selected"),
         pch=c(16,17,21),col=c(blue,orange,"black"),bty="n")
})
roc <- read_result("roc")
perf <- read_result("metrics")
with_png("heldout_roc", function() {
  par(mfrow=c(1,2),mar=c(5,5,3,1),las=1)
  for (i in seq_along(cohorts)) {
    co <- cohorts[i]
    plot(0:1,0:1,type="n",xlim=c(0,1),ylim=c(0,1),
         xlab="False positive rate",ylab="True positive rate",main=cohort_titles[i],asp=1)
    abline(0,1,lty=3,col="grey60")
    labs <- character()
    for (j in 1:2) {
      nm <- c("Anti-HCV alone","Two-phase")[j]
      clr <- c(blue,orange)[j]
      r <- roc[roc$cohort==co & roc$model==nm,]
      lines(r$fpr,r$tpr,col=clr,lwd=2)
      m <- perf[perf$cohort==co & perf$model==nm,]
      points(1-m$specificity,m$sensitivity,pch=19,col=clr)
      labs <- c(labs,sprintf("%s: %.3f",nm,m$AUC))
    }
    legend("bottomright",labs,col=c(blue,orange),lwd=2,bty="n",cex=.78)
  }
},width=2000,height=1100)

bins <- read_result("bins")
with_png("calibration", function() {
  par(mfrow=c(1,2),mar=c(5,5,3,1),las=1)
  for (i in seq_along(cohorts)) {
    plot(0:1,0:1,type="n",xlim=c(0,1),ylim=c(0,1),asp=1,
         xlab="Mean predicted probability",ylab="Observed fraction",main=cohort_titles[i])
    abline(0,1,lty=3,col="grey60")
    for (j in 1:2) {
      z <- bins[bins$cohort==cohorts[i] & bins$model==c("Anti-HCV alone","Two-phase")[j],]
      clr <- c(blue,orange)[j]
      segments(z$mean_probability,z$lower,z$mean_probability,z$upper,col=clr)
      lines(z$mean_probability,z$observed_fraction,type="b",pch=19,col=clr)
    }
    legend("topleft",c("Anti-HCV alone","Two-phase"),col=c(blue,orange),lwd=2,bty="n",cex=.8)
  }
},width=2000,height=1100)

flow <- read_result("flow")
with_png("screening_flow", function() {
  par(mfrow=c(1,2),mar=c(6,4,3,1))
  stages <- c("Phase 1 alert","Phase 2 alert","No alert")
  for (i in seq_along(cohorts)) {
    z <- flow[flow$cohort==cohorts[i],]
    mat <- sapply(stages,function(st) z$n[match(paste(st,0:1),paste(z$stage,z$R))])
    bp <- barplot(mat,col=c(grey,orange),names.arg=stages,las=2,ylim=c(0,max(colSums(mat))*1.25),
                  ylab="Records",main=cohort_titles[i],cex.names=.8)
    text(bp,colSums(mat),labels=colSums(mat),pos=3,cex=.8)
    legend("topright",c("RNA negative","RNA positive"),fill=c(grey,orange),bty="n",cex=.8)
  }
},width=2000,height=1200)

det <- read_result("detail")
lock <- read_result("locked_thresholds")
with_png("phase2_probability", function() {
  par(mfrow=c(1,2),mar=c(5,5,3,1),las=1)
  for (i in seq_along(cohorts)) {
    z <- det[det$cohort==cohorts[i] & !det$stage1,]
    plot(z$Alinity,z$probability2,pch=ifelse(z$R==1,17,16),
         col=ifelse(z$R==1,orange,grey),xlim=c(0,lock$cutoff1),ylim=c(0,1),
         xlab="Anti-HCV",ylab="Phase 2 probability",main=cohort_titles[i])
    abline(h=lock$cutoff2,lty=2,col=blue,lwd=2)
    legend("topright",c("RNA negative","RNA positive","Locked threshold"),
           pch=c(16,17,NA),lty=c(0,0,2),col=c(grey,orange,blue),bty="n",cex=.78)
  }
},width=2000,height=1100)

miss <- read_result("missingness")
with_png("missingness", function() {
  par(mar=c(6,5,3,1),las=1)
  cohorts_all <- c("development","test","temporal")
  vars <- unique(miss$variable)
  vals <- sapply(vars, function(v) miss$fraction[match(paste(cohorts_all,v),
                                           paste(miss$cohort,miss$variable))])
  barplot(100*vals,beside=TRUE,names.arg=vars,col=c(blue,orange,grey),
          ylab="Missing measurements (%)",main="Missingness before imputation",
          ylim=c(0,max(100*vals)*1.35),las=2)
  legend("topright",cohorts_all,fill=c(blue,orange,grey),bty="n",cex=.8)
})
