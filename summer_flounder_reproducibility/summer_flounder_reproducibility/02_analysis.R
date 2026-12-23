# 02 | Discrete-time migration GLMMs and figure outputs
# Run from the downloaded repository directory. Default: reuse the already calcualted bootstrap.

#working directory
setwd("T:/Personal Folders/Chase Wunder/summer_flounder_reproducibility_condensed/summer_flounder_reproducibility")

suppressPackageStartupMessages({
  library(tidyverse)
  library(glmmTMB)
  library(patchwork)
})

stopifnot(requireNamespace("flextable", quietly=TRUE), requireNamespace("officer", quietly=TRUE))

# Set SF_MODE = "full" only for re-running 2,000-replicate bootstrap.
mode <- Sys.getenv("SF_MODE", "cached")
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) == 1L && cli %in% c("cached", "full")) mode <- cli
stopifnot(mode %in% c("cached", "full"))
B <- 2000L
NSIM <- 2000L
NQ <- 201L
BOOT_BATCH <- 100L
use_cache <- mode == "cached"
run_influence <- !use_cache
input <- "data"
cache_dir <- if (use_cache) "cache" else "cache_rebuilt"
out <- file.path("results", mode)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(123)

# check saved data, cache files
inputs <- c("02_analysis.R", file.path(input, c("em_fish_days.csv", "imm_fish_days.csv",
           "em_prediction_calendar.csv", "imm_prediction_calendar.csv")))
stopifnot(all(file.exists(inputs)))
fingerprint <- tools::md5sum(inputs)
versions <- vapply(c("glmmTMB", "TMB", "Matrix", "dplyr", "readr", "purrr", "ggplot2", "patchwork"),
                   function(x) as.character(packageVersion(x)), character(1))
manifest_file <- file.path(cache_dir, "manifest.rds")
if (use_cache) {
  manifest <- readRDS(manifest_file)
  legacy_ok <- identical(unname(manifest$fingerprint[1]), "2e9cc9d463f33da16485148556fac2a0") &&
    file.exists("cache/compatible_analysis.md5") &&
    identical(unname(fingerprint[1]), trimws(readLines("cache/compatible_analysis.md5", n = 1L)))
  stopifnot(identical(fingerprint[-1], manifest$fingerprint[-1]),
            identical(manifest$B, B), identical(manifest$NQ, NQ),
            identical(fingerprint[1], manifest$fingerprint[1]) || legacy_ok)
  for (ph in c("em", "imm")) {
    cf <- file.path(cache_dir, paste0(ph, "_bootstrap_summary.rds"))
    stopifnot(file.exists(cf), identical(unname(tools::md5sum(cf)), manifest$cache_hash[[ph]]))
  }
  if (!identical(versions, manifest$versions))
    warning("Package versions differ from the full run; refitted coefficients and prediction grids will be checked.")
} else {
  dir.create(cache_dir, showWarnings = FALSE)
  if (file.exists(manifest_file)) unlink(manifest_file)
}

# read and check the prepared datesets
unique_key <- function(x,keys) stopifnot(!anyNA(x[keys]),!anyDuplicated(x[keys]))
read_input <- function(phase,kind) {
  path <- file.path(input,paste0(phase,'_',kind,'.csv'))
  x <- read_csv(path,show_col_types=FALSE,col_types=cols(.default=col_guess(),animal_id=col_character(),date=col_date(),entry_date=col_date(),event_date=col_date(),release_location=col_character(),immigration_inlet=col_character(),presence=col_integer(),length_mm=col_double(),photoperiod=col_double(),bay_temp_mean=col_double()))
  if(nrow(problems(x))) stop('CSV parsing error: ',path)
  x <- x %>% arrange(animal_id,date) %>% mutate(animal_id=factor(animal_id),release_location=factor(release_location))
  unique_key(x,c('animal_id','date'))
  x
}
datasets <- list()
for(phase in c('em','imm')) {

  d <- read_input(phase,'fish_days')
  f <- read_input(phase,'prediction_calendar')
  expected_n <- if(phase=='em') 61L else 41L
  expected_rows <- if(phase=='em') 5226L else 5342L
  expected_last <- as.Date(if(phase=='em') '2024-12-04' else '2025-06-24')
  calendar_start <- as.Date(if(phase=='em') '2024-06-01' else '2025-01-01')
  calendar_end <- as.Date(if(phase == 'em') '2024-12-31' else '2025-07-01')
  calendar_n <- as.integer(calendar_end-calendar_start)+1L
  stopifnot(nrow(f)==expected_n*calendar_n,min(f$date)==calendar_start,max(f$date)==calendar_end,
            all(table(f$animal_id)==calendar_n),all(f$presence==as.integer(f$date>=f$event_date)))
  temp <- if(phase=='em') 'bay_temp_mean' else 'bottom_temp_20m_c'
  stopifnot(nrow(d)==expected_rows,n_distinct(d$animal_id)==expected_n,sum(d$presence)==expected_n,max(d$event_date)==expected_last,
    all(d$date>=d$entry_date & d$date<=d$event_date),all(d$presence==as.integer(d$date==d$event_date)),
    identical(levels(d$animal_id),levels(f$animal_id)),identical(levels(d$release_location),levels(f$release_location)),
    all(is.finite(f[[temp]])),all(is.finite(f$photoperiod)),all(is.finite(f$length_mm)),
    !any(as.character(d$animal_id) %in% c('GB_07','B_02','GB_11')))
  matched <- f %>% filter(date>=entry_date,date<=event_date)
  stopifnot(isTRUE(all.equal(as.data.frame(d),as.data.frame(matched),check.attributes=FALSE,tolerance=1e-12)))
  datasets[[phase]] <- list(d=d, full=f)

}
write_csv(datasets$imm$d %>% filter(presence==1) %>% count(release_location,immigration_inlet,classification),file.path(out,'immigration_inlet_counts.csv'))

# Standardize on the common risk dataset; freeze scaling for bootstrap,
# sensitivity fits and prediction calendars
# day length calculated in 01_format_data.R.
prepare <- function(d, full, phase, temp) {
  bad <- d %>% filter(if_any(all_of(c(temp,'photoperiod')), ~ !is.finite(.x)))
  if(nrow(bad)) stop('Missing risk-set predictors: ',phase)
  vars <- c(temp,'photoperiod')
  sc <- tibble(variable=vars, center=sapply(d[vars],mean), scale=sapply(d[vars],sd))
  fish_lengths <- distinct(d,animal_id,length_mm)
  unique_key(fish_lengths,'animal_id')
  sc <- bind_rows(sc,tibble(variable='length_mm',center=mean(fish_lengths$length_mm),scale=sd(fish_lengths$length_mm)))
  stopifnot(all(is.finite(sc$scale)),all(sc$scale>0))
  write_csv(fish_lengths %>% summarise(n=n(),mean_mm=mean(length_mm),sd_mm=sd(length_mm),min_mm=min(length_mm),max_mm=max(length_mm)),file.path(out,paste0(phase,'_length_summary.csv')))
  standardize <- function(x) x %>% mutate(temperature_z=(.data[[temp]]-sc$center[1])/sc$scale[1],
    photoperiod_z=(photoperiod-sc$center[2])/sc$scale[2],
    length_z=(length_mm-sc$center[3])/sc$scale[3],
    day_z=(as.numeric(date-min(d$date))-mean(as.numeric(d$date-min(d$date))))/sd(as.numeric(d$date-min(d$date))),
    day_group=factor(date))
  full <- standardize(full)
  d <- standardize(d)
  write_csv(bind_rows(sc,tibble(variable='elapsed_day',center=mean(as.numeric(d$date-min(d$date))),scale=sd(as.numeric(d$date-min(d$date))))),file.path(out,paste0(phase,'_scaling.csv')))
  exposure <- if(phase=='imm') distinct(d,date,immigration_inlet,temperature_z,photoperiod_z) else distinct(d,date,temperature_z,photoperiod_z)
  write_csv(tibble(weighting=c('fish-days','unique exposure records'),
    r=c(cor(d$temperature_z,d$photoperiod_z),cor(exposure$temperature_z,exposure$photoperiod_z))),file.path(out,paste0(phase,'_correlations.csv')))
  # Prediction requires complete environmental history. Do not silently impute.
  first_gap <- full %>% filter(!is.finite(temperature_z)|!is.finite(photoperiod_z)|!is.finite(length_z)) %>% pull(date)
  if(length(first_gap)) {
    stop(phase,': missing full-calendar exposure on ',min(first_gap),'; resolve before predicting environmental CDF')
  }
  list(d=d,full=full)
}
specs <- list(null=character(),temperature='temperature_z',photoperiod='photoperiod_z',DOY='day_z',temperature_quad=c('temperature_z','I(temperature_z^2)'),photoperiod_quad=c('photoperiod_z','I(photoperiod_z^2)'))
fit <- function(d, vars, shared=FALSE) {
  f <- reformulate(c(vars,'length_z','release_location','(1|animal_id)',if(shared) '(1|day_group)'),response='presence')
  glmmTMB(f,data=d,family=binomial(link="logit"),na.action=na.fail)
}
ok <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess) && isTRUE(m$fit$convergence==0) && all(is.finite(fixef(m)$cond)) && is.finite(AIC(m))
safe_fit <- function(...) tryCatch(suppressWarnings(fit(...)),error=function(e) {
  # stop if overloaded
  if (grepl("stack overflow|stack usage|evaluation nested too deeply",
            conditionMessage(e), ignore.case=TRUE)) stop(e)
  NULL
})
# event-weighted environmental CDF, conditional on migration within the window.
env_cdf <- function(m, full, k, temp, phase, grid_x, equal_fish=FALSE) {
  if(!ok(m)) return(tibble())
  full <- arrange(full,animal_id,date)
  eta <- as.numeric(predict(m,newdata=full,re.form=NA,type='link',allow.new.levels=TRUE))
  z <- qnorm((seq_len(NQ)-.5)/NQ)*as.numeric(attr(VarCorr(m)$cond$animal_id,'stddev'))
  full$mass <- 0
  for(i in split(seq_len(nrow(full)),full$animal_id,drop=TRUE)) {
    h <- plogis(outer(eta[i],z,'+'))
    h[full$date[i]<full$entry_date[i],] <- 0
    q <- apply(h,2,function(v) v*c(1,head(cumprod(1-v),-1)))
    full$mass[i] <- rowMeans(matrix(q,nrow=length(i)))
  }
  full$window <- ave(full$mass, full$animal_id, FUN=sum)
  if(equal_fish) {
    if(any(full$window<=0 | !is.finite(full$window))) stop('Invalid event window mass')
    full$mass <- full$mass/full$window
  }
  xvar <- if(k=='temperature') temp else 'photoperiod'
  blocks <- c(list(Overall=full),split(full,as.character(full$release_location)))
  imap_dfr(blocks,function(a,g) {
    x <- a[[xvar]]; w <- a$mass; total <- sum(w)
    if(!is.finite(total)||total<=0) return(tibble())
    # Sort once; sum ties; evaluate right-continuous CDF on a fixed grid.
    u <- if(phase=='em') -x else x
    ug <- if(phase=='em') -grid_x else grid_x
    o <- order(u); u <- u[o]; w <- w[o]
    pr <- c(0,cumsum(w)/total)[findInterval(ug,u)+1L]
    med <- x[o][which(cumsum(w)>=total/2)[1]]
    tibble(x=grid_x,prob=pr,group=g,median_value=med,
           window_event_probability=mean(a$window[!duplicated(a$animal_id)]))
  })
}

# interpolate the exported CDF grid only
# on the numerical x-axis emigration CDFs are nonincreasing, 
#immigration CDFs are nondecreasing. 
monotone_cdf_grid <- function(p, phase, n_grid=2001L) {
  p %>% group_by(model,group) %>% group_modify(function(a,key) {
    a <- arrange(a,x)
    stopifnot(nrow(a)>=2L, all(is.finite(a$x)), !anyDuplicated(a$x),
              all(is.finite(a$prob)))
    direction <- if(phase=='em') -1 else 1
    xnew <- sort(unique(c(a$x,seq(min(a$x),max(a$x),length.out=n_grid))))
    interp <- function(y) {
      if(all(is.na(y))) return(rep(NA_real_,length(xnew)))
      if(any(!is.finite(y))) stop('Incomplete CDF grid or bootstrap bounds: ',key$model,' / ',key$group)
      if(any(direction*diff(y) < -1e-9)) stop('Nonmonotonic input CDF: ',key$model,' / ',key$group)
      # Correct roundoff, use shape-preserving cubic Hermite interpolation.
      y <- if(direction==1) cummax(y) else cummin(y)
      z <- splinefun(a$x,y,method='monoH.FC')(xnew)
      pmax(0,pmin(1,z))
    }
    lo <- interp(a$lower); hi <- interp(a$upper)
    tibble(x=xnew,prob=interp(a$prob),lower=pmin(lo,hi),upper=pmax(lo,hi))
  }) %>% ungroup()
}

plot_monotone_cdf <- function(ep, ev, phase, temp, out) {
  stopifnot(phase %in% c('em','imm'),
            all(c('model','group','x','prob','lower','upper','median_value') %in% names(ep)),
            all(c('animal_id','release_location','photoperiod',temp) %in% names(ev)))
  ep <- filter(ep,model %in% c('temperature','photoperiod'))
  ev <- distinct(ev,animal_id,.keep_all=TRUE)
  pal <- c('barnegat bay'='darkorange','great bay'='darkgray','avalon bays'='blue','Overall'='black')
  labels <- c('avalon bays'='Avalon','barnegat bay'='Barnegat Bay','great bay'='Great Bay','Overall'='Overall')
  stopifnot(all(ep$group %in% names(pal)),all(ev$release_location %in% names(pal)))
  medians <- distinct(ep,model,group,median_value)
  sm <- monotone_cdf_grid(ep,phase)
  theme_ms <- theme_bw(base_size=8)+theme(panel.grid=element_blank(),
    panel.border=element_rect(colour='black',linewidth=.5),legend.position='bottom',
    legend.text=element_text(size=8),legend.title=element_text(size=8))
  panel <- function(k,overall) {
    p <- filter(sm,model==k,(group=='Overall')==overall)
    v <- if(k=='temperature') temp else 'photoperiod'
    e <- ev %>% transmute(x=.data[[v]],group=if(overall) 'Overall' else as.character(release_location))
    stopifnot(nrow(p)>0,all(is.finite(e$x)))
    # Exact observed event ECDF knots
    o <- imap_dfr(split(e,e$group),function(a,g) {
      xx <- sort(unique(c(min(p$x),a$x,max(p$x))))
      tibble(x=xx,group=g,prob=vapply(xx,function(v) mean(if(phase=='em') a$x>=v else a$x<=v),numeric(1)))
    })
    ann <- medians %>% filter(model==k,(group=='Overall')==overall) %>%
      left_join(count(e,group,name='n'),by='group') %>%
      arrange(match(group,names(pal))) %>%
      mutate(label=paste0(if(overall) '' else paste0(unname(labels[group]),': '),
        'P50 = ',format(round(median_value,1),nsmall=1),if(k=='temperature') ' °C' else ' h',', n = ',n),
        y=if(phase=='em' && k=='temperature' && !overall) .25-.08*(row_number()-1) else .88-.08*(row_number()-1),
        x=if(phase=='em' && k=='temperature' && !overall) min(p$x) else if(phase=='em') max(p$x) else min(p$x))
    xlabel <- if(k=='photoperiod') 'Day length (h)' else if(phase=='em')
      'Estuary water temperature (°C)' else 'Ocean bottom temperature (°C)'
    g <- ggplot(p,aes(x,prob,colour=group,group=group))+
      geom_ribbon(aes(ymin=lower,ymax=upper),fill='gray70',colour=NA,alpha=.35,show.legend=FALSE)+
      geom_line(linewidth=.8,show.legend=!overall)+
      geom_step(data=o,direction=if(phase=='em') 'vh' else 'hv',linetype=2,linewidth=.45,show.legend=FALSE)+
      geom_rug(data=e,aes(x=x,colour=group),inherit.aes=FALSE,sides='t',length=grid::unit(.025,'npc'),show.legend=FALSE)+
      geom_text(data=ann,aes(x=x,y=y,label=label),inherit.aes=FALSE,colour='black',hjust=if(phase=='em' && k=='temperature' && !overall) 1 else 0,size=2.3,show.legend=FALSE)+
      scale_colour_manual(values=pal, breaks=names(pal)[1:3],
                          labels=unname(labels[names(pal)[1:3]]))+
      scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.25))+
      labs(x=xlabel,y=if(overall) paste('Cumulative proportion of',if(phase=='em') 'emigration' else 'immigration','events') else NULL,colour='Tagging location')+
      theme_ms+theme(axis.text.y=if(overall) element_text() else element_blank(),
                     axis.ticks.y=if(overall) element_line() else element_blank())
    if(phase=='em') g <- g+scale_x_reverse()
    g
  }
  f <- ((panel('photoperiod',TRUE)|panel('photoperiod',FALSE))/
         (panel('temperature',TRUE)|panel('temperature',FALSE)))+
       plot_layout(guides='collect') & theme(legend.position='bottom')
  filename <- paste0(if(phase=='em') 'Figure_7' else 'Figure_8', '.pdf')
  device <- if (capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(out,filename), f, device=device, width=7.4, height=6, bg='white')
  invisible(f)
}

run_phase <- function(phase,temp,raw) {

  pp <- prepare(raw$d,raw$full,phase,temp)
  d <- pp$d; full <- pp$full
  risk_audit <- d %>% arrange(animal_id,date) %>% group_by(animal_id) %>% summarise(n=n(),events=sum(presence),first=min(date),last=max(date),entry=dplyr::first(entry_date),event=dplyr::first(event_date),continuous=all(diff(as.integer(date))==1),event_last=dplyr::last(presence)==1,.groups='drop')
  stopifnot(all(risk_audit$events==1),all(risk_audit$first==risk_audit$entry),all(risk_audit$last==risk_audit$event),all(risk_audit$continuous),all(risk_audit$event_last))

  models <- map(specs, ~safe_fit(d,.x))

  # figure specifications; keep both linear and quadratic models.
  selected <- c(temperature=if(phase=='imm') 'temperature_quad' else 'temperature',photoperiod='photoperiod')
  selected_specs <- set_names(specs[unname(selected)],names(selected))
  selected_models <- set_names(models[unname(selected)],names(selected))
  allfits <- models

  metrics <- imap_dfr(allfits,function(m,k) {
    if(!ok(m)) return(tibble(model=k,converged=FALSE,AIC=NA_real_,fish_RE_SD=NA_real_,pdHess=if(is.null(m)) NA else isTRUE(m$sdr$pdHess)))
    tibble(model=k,converged=TRUE,AIC=AIC(m),fish_RE_SD=as.numeric(attr(VarCorr(m)$cond$animal_id,'stddev')),pdHess=isTRUE(m$sdr$pdHess))
  }) %>% mutate(phase=phase,fish=n_distinct(d$animal_id),fish_days=nrow(d),events=sum(d$presence),
    near_zero_RE=fish_RE_SD<0.001,
    delta_AIC=if(any(converged)) AIC-min(AIC,na.rm=TRUE) else NA_real_,
    weight=exp(-delta_AIC/2)/sum(exp(-delta_AIC/2),na.rm=TRUE))
  if(!all(metrics$converged)) stop(phase,': candidate model failed to converge.')
  co <- imap_dfr(allfits,function(m,k) {
    if(!ok(m)) return(tibble())
    as.data.frame(summary(m)$coefficients$cond) %>% rownames_to_column('term') %>% mutate(model=k,phase=phase,.before=1)
  })
  # Four selected environmental models versus covariate-only baselines; no joint environmental model.
  lrt <- function(reduced, alternative, label) {
    if(!ok(reduced)||!ok(alternative)) return(tibble(phase=phase,term=label,LR=NA_real_,df=NA_real_,p=NA_real_))
    l0 <- logLik(reduced); l1 <- logLik(alternative)
    df <- attr(l1,'df')-attr(l0,'df'); lr <- 2*(as.numeric(l1)-as.numeric(l0))
    if(df<=0 || lr < -1e-5) return(tibble(phase=phase,term=label,LR=lr,df=df,p=NA_real_))
    tibble(phase=phase,term=label,LR=max(0,lr),df=df,p=pchisq(max(0,lr),df,lower.tail=FALSE))
  }
  tests <- map_dfr(c('temperature','photoperiod'),~lrt(models$null,models[[selected[[.x]]]],selected[[.x]]))
  nonlinear_tests <- map_dfr(c('temperature','photoperiod'),~lrt(models[[.x]],models[[paste0(.x,'_quad')]],.x))
  # Boundary random-effect sensitivity: same event-history likelihood, no frailty.

  glm_sensitivity <- imap_dfr(specs[unname(selected)],function(v,k) {
    m <- glm(reformulate(c(v,'length_z','release_location'),response='presence'),data=d,family=binomial('logit'),na.action=na.fail)
    as.data.frame(coef(summary(m))) %>% rownames_to_column('term') %>% mutate(model=k,AIC=AIC(m),converged=m$converged,.before=1)
  })
  write_csv(glm_sensitivity,file.path(out,paste0(phase,'_GLM_sensitivity.csv')))
  # Supporting checks for the four reported models only; not candidate selection.

  sens <- imap_dfr(selected_specs,function(v,k) {
    m <- safe_fit(d,v,shared=TRUE)
    if(!ok(m)) return(tibble(model=unname(selected[k]),converged=FALSE))
    as.data.frame(summary(m)$coefficients$cond) %>% rownames_to_column('term') %>% mutate(model=unname(selected[k]),converged=TRUE,date_RE_SD=as.numeric(attr(VarCorr(m)$cond$day_group,'stddev')),.before=1)
  })
  write_csv(sens,file.path(out,paste0(phase,'_date_RE_sensitivity.csv')))
  influence <- NULL
  if(run_influence) {

  influence <- imap_dfr(selected_specs,function(v,k) {

    base <- summary(selected_models[[k]])$coefficients$cond
    map_dfr(unique(as.character(d$animal_id)),function(id) {
      dd <- filter(d,animal_id!=id) %>% mutate(animal_id=droplevels(animal_id))
      m <- safe_fit(dd,v)
      if(!ok(m)) return(tibble(model=unname(selected[k]),omitted=id,converged=FALSE))
      cf <- fixef(m)$cond; terms <- intersect(v,names(cf))
      tibble(model=unname(selected[k]),omitted=id,converged=TRUE,term=terms,estimate=unname(cf[terms]),change_SE=unname((cf[terms]-base[terms,'Estimate'])/base[terms,'Std. Error']))
    })
  })
  write_csv(influence,file.path(out,paste0(phase,'_individual_influence.csv')))
  }
  # Grouped CV: hold out entire fish, integrate the random intercept over
  # its population distribution, score the whole observed event history.
  # Same folds for every model; conditional on this year's environmental record.
  {

    set.seed(if(phase=='em') 501L else 502L)
    folds <- d %>% distinct(animal_id,release_location) %>% group_by(release_location) %>%
      mutate(fold=sample(rep(1:5,length.out=n()))) %>% ungroup()
    write_csv(folds,file.path(out,paste0(phase,'_CV_folds.csv')))
    cv <- map_dfr(1:5,function(k) {

      ids <- folds$animal_id[folds$fold==k]
      train <- filter(d,!animal_id %in% ids) %>% mutate(animal_id=droplevels(animal_id))
      test <- filter(d,animal_id %in% ids)
      for(v in c('temperature_z','photoperiod_z','length_z','day_z')) {
        a <- if(v=='length_z') distinct(train,animal_id,length_z)[[v]] else train[[v]]
        ctr <- mean(a); ss <- sd(a); stopifnot(is.finite(ss),ss>0)
        train[[v]] <- (train[[v]]-ctr)/ss; test[[v]] <- (test[[v]]-ctr)/ss
      }
      imap_dfr(specs,function(v,key) {
        m <- safe_fit(train,v)
        if(!ok(m)) return(tibble(fold=k,model=key,animal_id=as.character(ids),log_score=NA_real_))
        eta <- predict(m,newdata=test,type='link',re.form=NA,allow.new.levels=TRUE)
        z <- qnorm((seq_len(NQ)-.5)/NQ)*as.numeric(attr(VarCorr(m)$cond$animal_id,'stddev'))
        ix <- split(seq_len(nrow(test)),test$animal_id,drop=TRUE)
        imap_dfr(ix,function(i,id) {
          e <- outer(as.numeric(eta[i]),z,'+')
          ll <- colSums(ifelse(matrix(test$presence[i],nrow=length(i),ncol=length(z))==1,
            plogis(e,log.p=TRUE),plogis(e,lower.tail=FALSE,log.p=TRUE)))
          mx <- max(ll)
          tibble(fold=k,model=key,animal_id=id,log_score=mx+log(mean(exp(ll-mx))))
        })
      })
    })
    write_csv(cv,file.path(out,paste0(phase,'_CV_fish_scores.csv')))
    cv_summary <- cv %>% group_by(model) %>% summarise(fish_scored=sum(is.finite(log_score)),
      mean_log_score=if(all(is.finite(log_score)) && n()==n_distinct(d$animal_id)) mean(log_score) else NA_real_,.groups='drop')
    metrics <- left_join(metrics,cv_summary,by='model')
    if(any(!is.finite(metrics$mean_log_score))) warning(phase,': incomplete grouped CV; review fold scores')
  }
  # Whole-history bootstrap, stratified by tagging location. Give duplicate
  # sampled fish new IDs. Environmental histories treated as fixed.
  histories <- split(d,d$animal_id,drop=TRUE)
  strata <- d %>% distinct(animal_id,release_location) %>% split(.$release_location)
  if(!nrow(full)) stop(phase,': no complete prediction calendar')
  grids <- list(temperature=sort(unique(full[[temp]])),photoperiod=sort(unique(full$photoperiod)))
  # Limit plotting grid to 301 evenly spaced points, retain exact weighted median.
  grids <- map(grids,~seq(min(.x),max(.x),length.out=301))

  ep <- imap_dfr(selected_models,~mutate(env_cdf(.x,full,.y,temp,phase,grids[[.y]]),model=.y))
  eq <- imap_dfr(selected_models,~mutate(env_cdf(.x,full,.y,temp,phase,grids[[.y]],equal_fish=TRUE),model=.y))
  write_csv(left_join(ep %>% distinct(model,group,pooled_P50=median_value,window_event_probability),eq %>% distinct(model,group,equal_fish_P50=median_value),by=c('model','group')) %>% mutate(difference=equal_fish_P50-pooled_P50),file.path(out,paste0(phase,'_CDF_weighting_sensitivity.csv')))
  if(use_cache) {
    cached <- readRDS(file.path(cache_dir,paste0(phase,'_bootstrap_summary.rds')))
    # Do not combine archived intervals with substantively changed point fits.
    cf <- co %>% select(model,term,Estimate) %>% arrange(model,term)
    if(!isTRUE(all.equal(cf,cached$point_coefficients,tolerance=1e-5,check.attributes=FALSE))) stop(phase,': refitted coefficients differ from archived full run; archived bootstrap is not compatible with these fits.')
    if(!isTRUE(all.equal(metrics %>% select(model,fish_RE_SD) %>% arrange(model),cached$point_random_effects,tolerance=1e-5,check.attributes=FALSE))) stop(phase,': refitted random-effect variance differs from cache; archived bootstrap is not compatible with these fits.')
    if(!identical(grids,cached$grids)) stop(phase,': prediction grid differs from cache; archived bootstrap is not compatible with these fits.')
    bc <- cached$coefficients
    status <- cached$status
    ebands <- cached$bands
    mb <- cached$medians
    p50_reps <- cached$p50_reps
    write_csv(cached$influence,file.path(out,paste0(phase,'_individual_influence.csv')))
  } else {
  # Full mode saves batches to disk so an interrupted run can resume.
  # The original replicate sequence is preserved by restoring the exact RNG
  # state at the last completed batch. No model or resampling changes.

  set.seed(if(phase=='em') 123L else 124L)
  checkpoint_dir <- file.path(out, 'bootstrap_checkpoints', phase)
  checkpoint_meta <- list(fingerprint=fingerprint, versions=versions,
                          R=R.version.string, RNGkind=RNGkind(),
                          B=B, NQ=NQ, batch_size=BOOT_BATCH, phase=phase)
  batch_starts <- seq.int(1L, B, by=BOOT_BATCH)
  batch_files <- file.path(checkpoint_dir,
                          sprintf('batch_%05d.rds', batch_starts))
  dir.create(checkpoint_dir, recursive=TRUE, showWarnings=FALSE)
  for(batch_index in seq_along(batch_starts)) {
    first_rep <- batch_starts[batch_index]
    last_rep <- min(B, first_rep + BOOT_BATCH - 1L)
    reps <- seq.int(first_rep,last_rep)
    checkpoint_file <- batch_files[batch_index]
    if(file.exists(checkpoint_file)) {
      batch <- readRDS(checkpoint_file)
      if(!identical(batch$meta,checkpoint_meta) || !identical(batch$reps,reps) ||
         !is.integer(batch$rng) || nrow(batch$status)!=length(reps)*length(selected) ||
         !identical(sort(unique(batch$status$rep)),reps)) {
        stop('Checkpoint mismatch: ',checkpoint_file,
             '. Move or remove this phase checkpoint folder before restarting with changed code/data/settings.')
      }
      assign('.Random.seed',batch$rng,envir=.GlobalEnv)

      rm(batch)
      next
    }
    # An absent earlier batch with an existing later batch cannot be resumed
    # safely without recomputing the remainder of the random sequence.
    if(batch_index<length(batch_files) &&
       any(file.exists(batch_files[seq.int(batch_index+1L,length(batch_files))]))) {
      stop('Noncontiguous checkpoints in ',checkpoint_dir,
           '. Move or remove this phase checkpoint folder before restarting.')
    }

    boot_env <- vector('list',length(reps))
    boot_coef <- vector('list',length(reps))
    boot_status <- vector('list',length(reps))
    for(j in seq_along(reps)) {
      b <- reps[j]

      ids <- unlist(lapply(strata,function(x) sample(as.character(x$animal_id),nrow(x),replace=TRUE)),use.names=FALSE)
      bd <- map2_dfr(ids,seq_along(ids),~mutate(histories[[.x]],animal_id=paste0('boot_',.y))) %>% mutate(animal_id=factor(animal_id))
      bm <- map(selected_specs,~safe_fit(bd,.x))
      boot_coef[[j]] <- imap_dfr(bm,function(m,k) {
        if(!ok(m)) return(tibble())
        cf <- fixef(m)$cond; keep <- names(cf)
        tibble(rep=b,model=unname(selected[k]),term=keep,estimate=unname(cf[keep]))
      })
      prediction_errors <- set_names(rep(NA_character_,length(selected)),names(selected))
      boot_env[[j]] <- imap_dfr(bm,function(m,k) {
        if(!ok(m)) return(tibble())
        tryCatch({
          z <- env_cdf(m,full,k,temp,phase,grids[[k]])
          if(nrow(z)!=length(grids[[k]])*(n_distinct(full$release_location)+1L) || any(!is.finite(z$prob)) || any(!is.finite(z$median_value))) stop('Incomplete CDF prediction')
          mutate(z,rep=b,model=k)
        },error=function(e) {
          if (grepl("stack overflow|stack usage|evaluation nested too deeply",
                    conditionMessage(e), ignore.case=TRUE)) stop(e)
          prediction_errors[k]<<-conditionMessage(e); tibble()
        })
      })
      boot_status[[j]] <- tibble(rep=b,model=unname(selected),
        converged=unname(map_lgl(bm,ok)),
        cdf_success=names(selected) %in% boot_env[[j]]$model,
        prediction_error=unname(prediction_errors))
      rm(bm,bd)
    }
    batch <- list(meta=checkpoint_meta,reps=reps,
                  coefficients=bind_rows(boot_coef),status=bind_rows(boot_status),
                  env=bind_rows(boot_env),rng=get('.Random.seed',envir=.GlobalEnv))
    {
      # Write a completed batch atomically.
      # An interrupted write will not be mistaken for a completed batch.
      tmp <- paste0(checkpoint_file,'.tmp')
      saveRDS(batch,tmp,compress='gzip')
      if(!file.rename(tmp,checkpoint_file)) stop('Cannot finalize checkpoint: ',checkpoint_file)

    }
    assign('.Random.seed',batch$rng,envir=.GlobalEnv)
    rm(batch,boot_env,boot_coef,boot_status)
    invisible(gc())
  }

  # Read only the component currently needed. Original replicate-level output
  # and percentile CI computation are preserved.
  combine_component <- function(component)
    bind_rows(lapply(batch_files, function(path) readRDS(path)[[component]]))
  bc <- combine_component('coefficients')
  status <- combine_component('status')
  eb <- combine_component('env')
  invisible(gc())
  stopifnot(nrow(status)==B*length(selected),
            !anyDuplicated(status[c('rep','model')]),
            identical(sort(unique(status$rep)),seq_len(B)))
  if(!nrow(eb) || !all(names(selected) %in% eb$model)) stop(phase,': missing bootstrap CDFs; review bootstrap status')

  saveRDS(eb,file.path(out,paste0(phase,'_bootstrap_CDF_replicates.rds')),compress='gzip')

  p50_reps <- distinct(eb,rep,model,group,median_value,window_event_probability)
  ebands <- eb %>% group_by(model,group,x) %>% summarise(lower=quantile(prob,.025),upper=quantile(prob,.975),success=n(),.groups='drop')
  mb <- eb %>% distinct(rep,model,group,median_value) %>% group_by(model,group) %>% summarise(lower=quantile(median_value,.025),upper=quantile(median_value,.975),success=n(),.groups='drop')
  saveRDS(list(point_coefficients=co %>% select(model,term,Estimate) %>% arrange(model,term),
    point_random_effects=metrics %>% select(model,fish_RE_SD) %>% arrange(model),
    grids=grids,coefficients=bc,status=status,bands=ebands,medians=mb,p50_reps=p50_reps,influence=influence),
    file.path(cache_dir,paste0(phase,'_bootstrap_summary.rds')),compress='xz')
  rm(eb)
  invisible(gc())
  }
  stopifnot(nrow(status) == 2L * B, !anyDuplicated(status[c('rep','model')]),
            identical(sort(unique(status$rep)), seq_len(B)))
  write_csv(status,file.path(out,paste0(phase,'_bootstrap_status.csv')))
  write_csv(status %>% group_by(model) %>% summarise(attempted=n(),fit_success=sum(converged),cdf_success=sum(cdf_success),.groups='drop'),file.path(out,paste0(phase,'_bootstrap_success.csv')))
  if(!nrow(bc)||!all(unname(selected) %in% bc$model)) stop(phase,': bootstrap failed')
  ci <- bc %>% group_by(model,term) %>% summarise(success=n(),lower=quantile(estimate,.025),upper=quantile(estimate,.975),.groups='drop')
  write_csv(bc,file.path(out,paste0(phase,'_bootstrap_coefficients.csv')))
  write_csv(ci,file.path(out,paste0(phase,'_bootstrap_CI.csv')))
  if(nrow(ci)<4L || any(ci$success<.9*B)) warning(phase,': fewer than 90% successful bootstrap fits; interpret intervals cautiously')
  ev <- d %>% filter(presence==1) %>% distinct(animal_id,.keep_all=TRUE)
  # Environmental CDF figure: observed event ECDF and model-derived event CDF.
  write_csv(p50_reps,file.path(out,paste0(phase,'_bootstrap_P50_replicates.csv')))
  if(any(colMeans(matrix(status$cdf_success,ncol=2,byrow=TRUE))<.9)) warning(phase,': fewer than 90% successful CDF predictions; review before publication')
  ep <- left_join(ep,ebands,by=c('model','group','x'))
  ep <- ep %>% mutate(fitted_model=unname(selected[model]))
  write_csv(ep,file.path(out,paste0(phase,'_environmental_CDF_predictions.csv')))
  medians <- ep %>% distinct(model,fitted_model,group,median_value,window_event_probability)
  observed_medians <- bind_rows(ev %>% summarise(temperature=median(.data[[temp]]),photoperiod=median(photoperiod)) %>% mutate(group='Overall'),ev %>% group_by(release_location) %>% summarise(temperature=median(.data[[temp]]),photoperiod=median(photoperiod),.groups='drop') %>% mutate(group=as.character(release_location)) %>% select(-release_location)) %>% pivot_longer(c(temperature,photoperiod),names_to='model',values_to='observed_median')
  write_csv(left_join(medians,mb,by=c('model','group')) %>% left_join(observed_medians,by=c('model','group')),file.path(out,paste0(phase,'_environmental_CDF_medians.csv')))
  calibration <- imap_dfr(selected_models,function(m,k) {
    v <- if(k=='temperature') temp else 'photoperiod'
    x <- sort(unique(c(full[[v]],ev[[v]])))
    a <- env_cdf(m,full,k,temp,phase,x)
    a %>% group_by(group) %>% group_modify(~{
      values <- if(.y$group=='Overall') ev[[v]] else ev[[v]][as.character(ev$release_location)==.y$group]
      obs <- vapply(.x$x,function(xx) mean(if(phase=='em') values>=xx else values<=xx),numeric(1))
      tibble(max_CDF_difference=max(abs(.x$prob-obs)),observed_median=median(values),predicted_P50=first(.x$median_value))
    }) %>% ungroup() %>% mutate(model=unname(selected[k]))
  })
  write_csv(calibration,file.path(out,paste0(phase,'_CDF_calibration.csv')))

  plot_monotone_cdf(ep,ev,phase,temp,out)
  # Length association from each selected separate model, reported per 10 mm.
  length_sd <- sd(distinct(d,animal_id,length_mm)$length_mm)
  length_coef <- filter(co,model %in% unname(selected),term=='length_z') %>%
    left_join(filter(ci,model %in% unname(selected),term=='length_z'),by=c('model','term')) %>%
    mutate(OR_per_10mm=exp(Estimate*10/length_sd),
           OR_lower=exp(lower*10/length_sd),OR_upper=exp(upper*10/length_sd))
  write_csv(length_coef,file.path(out,paste0(phase,'_length_effect.csv')))
  saveRDS(allfits,file.path(out,paste0(phase,'_models.rds')))

  list(metrics=metrics,co=co,tests=tests,nonlinear=mutate(nonlinear_tests,phase=phase),
       bootstrap=mutate(ci,phase=phase),
       p50=left_join(medians,mb,by=c('model','group')) %>% left_join(observed_medians,by=c('model','group')) %>% mutate(phase=phase),
       d=d, f=full, models=models, temp=temp, calibration=calibration,
       influence=if(use_cache) cached$influence else influence, date_sensitivity=sens)
}
res <- list(imm=run_phase('imm','bottom_temp_20m_c',datasets$imm),
            em=run_phase('em','bay_temp_mean',datasets$em))

# combined manuscript tables 
tables <- list(
  model_diagnostics=map_dfr(res,'metrics'),
  model_coefficients=map_dfr(res,'co'),
  primary_LRT_Holm=map_dfr(res,'tests') %>% mutate(p_Holm=p.adjust(p,method='holm',n=4)),
  quadratic_LRT_Holm=map_dfr(res,'nonlinear') %>% mutate(p_Holm=p.adjust(p,method='holm',n=4)),
  manuscript_selected_coefficients=inner_join(map_dfr(res,'co'),map_dfr(res,'bootstrap'),by=c('phase','model','term')),
  manuscript_P50=map_dfr(res,'p50'))
iwalk(tables, ~write_csv(.x, file.path(out,paste0(.y,'.csv'))))

# survival checks for final models
event_checks <- local({
  diag_dir <- file.path(out, "event_history_validation")
  dir.create(diag_dir, showWarnings=FALSE, recursive=TRUE)
  set.seed(20261201)
  write <- function(x,name) write_csv(x, file.path(diag_dir,paste0(name,'.csv')))
  prepare <- function(phase) {
    a <- res[[phase]]
    a$f <- a$f %>% filter(date >= entry_date) %>% arrange(animal_id,date) %>% as.data.frame()
    a$d <- a$d %>% arrange(animal_id,date) %>% as.data.frame()
    a
  }
# single Gaussian cross the whole fish history 
make_mass <- function(eta,sd,nq) {
 z <- qnorm((seq_len(nq)-.5)/nq)*sd
 h <- plogis(outer(eta,z,'+'))
 q <- vapply(seq_along(z),function(j){v<-h[,j]; v*c(1,head(cumprod(1-v),-1))},numeric(length(eta)))
 mass <- rowMeans(matrix(q,nrow=length(eta))); total <- sum(mass)
 if(!is.finite(total)||total<=0) stop('Zero event probability in window')
 list(p=mass/total,window=total)
}
# every replicate samples one event date per fish, then generates a new risk
# set from entry through that simulated date. 
# conditional hazard = event mass divided by remaining event mass
run <- function(a,phase,k) {
 m <- a$models[[k]]; stopifnot(inherits(m,'glmmTMB'),isTRUE(m$sdr$pdHess),m$fit$convergence==0,nobs(m)==nrow(a$d))
 f <- a$f; d <- a$d; dates <- seq(min(f$date),max(f$date),by='day'); nd <- length(dates)
 eta <- as.numeric(predict(m,newdata=f,type='link',re.form=NA,allow.new.levels=TRUE)); stopifnot(all(is.finite(eta)))
 sd <- as.numeric(attr(VarCorr(m)$cond$animal_id,'stddev')); stopifnot(length(sd)==1,is.finite(sd))
 groups <- split(seq_len(nrow(f)),f$animal_id,drop=TRUE); nf<-length(groups)
 xvar <- if(grepl('temperature',k)) a$temp else 'photoperiod'
 fish <- lapply(groups,function(i){p<-make_mass(eta[i],sd,NQ); den<-rev(cumsum(rev(p$p))); h<-ifelse(den>0,p$p/den,0); h<-pmin(1,pmax(0,h)); list(p=p$p,h=h,day=match(f$date[i],dates),x=f[[xvar]][i],window=p$window,obs=match(f$event_date[i][1],f$date[i]))})
 stopifnot(all(vapply(fish,function(v)!is.na(v$obs)&&v$p[v$obs]>0,logical(1))))
 # Numerical check
 err <- vapply(seq_along(groups),function(j){i<-groups[[j]]; p2<-make_mass(eta[i],sd,2L*NQ); max(abs(cumsum(p2$p)-cumsum(fish[[j]]$p)))},numeric(1))
 write(data.frame(animal_id=names(groups),window_probability=vapply(fish,`[[`,numeric(1),'window'),integration_max_CDF_change=err),paste(phase,k,'window_audit',sep='_'))
 # calendar lags. 
 acf_calc <- function(r) vapply(1:30,function(l){if(length(r)<=l+3) return(NA_real_); x<-head(r,-l); y<-tail(r,-l); ok<-is.finite(x)&is.finite(y); if(sum(ok)<8||sd0(x[ok])==0||sd0(y[ok])==0) NA_real_ else cor(x[ok],y[ok])},numeric(1))
 sd0 <- stats::sd
 pred_day <- numeric(nd); xx<-unlist(lapply(fish,`[[`,'x')); ww<-unlist(lapply(fish,`[[`,'p'))/nf; ord<-order(xx); gx<-sort(unique(xx)); cdf<-c(0,cumsum(ww[ord])); target<-cdf[findInterval(gx,xx[ord])+1L]
 for(v in fish) pred_day[v$day]<-pred_day[v$day]+v$p
 pred_date_cdf <- cumsum(pred_day)/nf
 calc <- function(ev) {
  O<-E<-V<-R<-numeric(nd); values<-numeric(nf)
  for(j in seq_len(nf)) {v<-fish[[j]]; e<-ev[j]; idx<-seq_len(e); days<-v$day[idx]; h<-v$h[idx]; R[days]<-R[days]+1; E[days]<-E[days]+h; V[days]<-V[days]+h*(1-h); O[tail(days,1)]<-O[tail(days,1)]+1; values[j]<-v$x[e]}
  residual<-ifelse(V>=0.1,(O-E)/sqrt(V),NA_real_); ac<-acf_calc(residual); ok<-is.finite(residual)
  stats<-c(daily_dispersion=mean(residual[ok]^2),max_daily_residual=max(abs(residual[ok])),max_abs_acf_1_7=max(abs(ac[1:7]),na.rm=TRUE),max_abs_acf_1_30=max(abs(ac),na.rm=TRUE),date_CDF_error=max(abs(cumsum(O)/nf-pred_date_cdf)),environment_CDF_error=max(abs(ecdf(values)(gx)-target)))
  list(stats=stats,acf=ac,counts=O,expected=E,risk=R,residual=residual)
 }
 obs<-calc(vapply(fish,`[[`,integer(1),'obs')); sims<-matrix(NA_real_,NSIM,length(obs$stats),dimnames=list(NULL,names(obs$stats))); acs<-matrix(NA_real_,NSIM,30); counts<-matrix(NA_real_,NSIM,nd)
 for(b in seq_len(NSIM)){ ev<-vapply(fish,function(v) sample.int(length(v$p),1,prob=v$p),integer(1)); s<-calc(ev); sims[b,]<-s$stats; acs[b,]<-s$acf; counts[b,]<-cumsum(s$counts)/nf}
 q <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
 summary<-do.call(rbind,lapply(seq_along(obs$stats),function(j){v<-sims[,j]; v<-v[is.finite(v)]; o<-obs$stats[j]; n<-length(v); lo<-(1+sum(v<=o))/(n+1); hi<-(1+sum(v>=o))/(n+1); data.frame(phase=phase,model=k,statistic=names(obs$stats)[j],observed=o,sim_median=q(v,.5),sim_lower=q(v,.025),sim_upper=q(v,.975),simulations=n,p_lower=lo,p_upper=hi,tail_area=if(j==1) min(1,2*min(lo,hi)) else hi)}))
 write(data.frame(replicate=seq_len(NSIM),sims),paste(phase,k,'simulation_statistics',sep='_'))
 ac<-data.frame(lag=1:30,observed=obs$acf,lower=apply(acs,2,q,p=.025),upper=apply(acs,2,q,p=.975),median=apply(acs,2,q,p=.5)); write(ac,paste(phase,k,'ACF_envelope',sep='_'))
 dd<-data.frame(date=dates,observed=cumsum(obs$counts)/nf,predicted=pred_date_cdf,lower=apply(counts,2,q,p=.025),upper=apply(counts,2,q,p=.975),events=obs$counts,expected_at_risk=obs$expected,at_risk=obs$risk,residual=obs$residual); write(dd,paste(phase,k,'daily_check',sep='_'))
 summary
}
  checks <- map_dfr(c('em','imm'), function(phase) {
    a <- prepare(phase)
    map_dfr(c(if(phase=='em') 'temperature' else 'temperature_quad','photoperiod'),
            ~run(a,phase,.x))
  })
  write(checks,'combined_event_history_checks')
  checks
})

# manuscript tables 
period <- function(x) recode(x, em="Emigration", imm="Immigration")
model_name <- function(x) recode(x, null="Baseline", temperature="Temperature",
  temperature_quad="Temperature (quadratic)", photoperiod="Day length",
  photoperiod_quad="Day length (quadratic)", DOY="DOY")
site_name <- function(x) recode(x, `avalon bays`="Avalon", `great bay`="Great Bay",
  `barnegat bay`="Barnegat Bay", Overall="Overall")
term_name <- function(x, model) case_when(
  x=="temperature_z" & model=="temperature_quad" ~ "Temperature (linear term)",
  x=="temperature_z" ~ "Temperature",
  x=="I(temperature_z^2)" ~ "Temperature (quadratic term)",
  x=="photoperiod_z" ~ "Day length", x=="length_z" ~ "Fish length",
  x=="release_locationbarnegat bay" ~ "Barnegat Bay",
  x=="release_locationgreat bay" ~ "Great Bay", TRUE ~ x)
fmt <- function(x, digits=3) ifelse(is.na(x), "—", formatC(x, digits=digits, format="f"))
p_fmt <- function(x) ifelse(is.na(x), "—", ifelse(x < 0.001, "<0.001", fmt(x)))
ci_fmt <- function(lo, hi, digits=3) paste0(fmt(lo,digits), " to ", fmt(hi,digits))
phase_order <- c("em","imm")
model_order <- c("temperature","temperature_quad","photoperiod")
site_order <- c("Overall","barnegat bay","great bay","avalon bays")
env_terms <- c("temperature_z","I(temperature_z^2)","photoperiod_z")

# Table 1: candidate model comparison.
t1 <- tables$model_diagnostics %>% arrange(match(phase,phase_order),delta_AIC) %>%
  transmute(Period=period(phase), Model=model_name(model), AIC=fmt(AIC,2),
    `ΔAIC`=fmt(delta_AIC,2), `AIC weight`=p_fmt(weight),
    `CV log score`=fmt(mean_log_score), `Fish RE SD`=ifelse(fish_RE_SD<0.001,"<0.001",fmt(fish_RE_SD)))

# Table 2 and S1: selected coefficients and model-leveltests.
coef_table <- function(x) x %>%
  arrange(match(phase,phase_order),match(model,model_order),
          match(term,c("(Intercept)",env_terms,"length_z","release_locationbarnegat bay","release_locationgreat bay"))) %>%
  transmute(Period=period(phase), Model=model_name(model), Term=term_name(term,model),
    `β`=fmt(Estimate), SE=fmt(`Std. Error`), `95% bootstrap CI`=ci_fmt(lower,upper))
t2 <- tables$manuscript_selected_coefficients %>%
  filter(term %in% c(env_terms,"length_z")) %>% coef_table()
s1 <- coef_table(tables$manuscript_selected_coefficients)
lrt_table <- function(x) x %>% arrange(match(phase,phase_order), match(term,model_order)) %>%
  transmute(Period=period(phase), Model=model_name(term), `χ²`=fmt(LR,2),
            df, `Raw p`=p_fmt(p), `Holm p`=p_fmt(p_Holm))
t2_tests <- lrt_table(tables$primary_LRT_Holm)
s2_tests <- lrt_table(tables$quadratic_LRT_Holm)

# Table 3: environmental P50, observed medians and sample sizes.
sample_sizes <- imap_dfr(res,function(a,phase) {
  ev <- filter(a$d,presence==1)
  bind_rows(tibble(group="Overall",n=nrow(ev)),
            ev %>% count(release_location,name="n") %>% transmute(group=as.character(release_location),n)) %>%
    mutate(phase=phase)
})
t3 <- tables$manuscript_P50 %>%
  mutate(observed=fmt(observed_median,2), interval=paste0(fmt(median_value,2)," (",ci_fmt(lower,upper,2),")")) %>%
  select(phase,group,model,observed,interval) %>%
  pivot_wider(names_from=model,values_from=c(observed,interval)) %>%
  left_join(sample_sizes,by=c("phase","group")) %>%
  arrange(match(phase,phase_order),match(group,site_order)) %>%
  transmute(Period=period(phase), `Tagging location`=site_name(group), n,
    `Observed temp. (°C)`=observed_temperature, `Temp. P50 (95% CI), °C`=interval_temperature,
    `Observed day length (h)`=observed_photoperiod, `Day length P50 (95% CI), h`=interval_photoperiod)

# Table S2: event-history checks, influence and sensitivity
cal <- imap_dfr(res, ~mutate(.x$calibration,phase=.y)) %>%
  filter(group=="Overall") %>% select(phase,model,max_CDF_difference)
inf <- imap_dfr(res, ~mutate(.x$influence,phase=.y)) %>% group_by(phase,model) %>%
  summarise(max_change=if(any(is.finite(change_SE))) max(abs(change_SE),na.rm=TRUE) else NA_real_,.groups="drop")
s2 <- event_checks %>% select(phase,model,statistic,tail_area) %>%
  pivot_wider(names_from=statistic,values_from=tail_area) %>%
  left_join(cal,by=c("phase","model")) %>% left_join(inf,by=c("phase","model")) %>%
  arrange(match(phase,phase_order),match(model,model_order)) %>%
  transmute(Period=period(phase), Model=model_name(model), Disp.=fmt(daily_dispersion),
    `ACF 1–7 d`=fmt(max_abs_acf_1_7), `ACF 1–30 d`=fmt(max_abs_acf_1_30),
    `Date CDF`=fmt(date_CDF_error), `Env. CDF error`=fmt(max_CDF_difference),
    `Max. Δβ / SE`=fmt(max_change))
date_sens <- imap_dfr(res, ~mutate(.x$date_sensitivity,phase=.y)) %>%
  select(phase,model,term,date_RE_SD,Estimate,`Std. Error`) %>%
  rename(date_beta=Estimate,date_se=`Std. Error`)
s2_date <- tables$manuscript_selected_coefficients %>% filter(term %in% env_terms) %>%
  left_join(date_sens,by=c("phase","model","term")) %>%
  arrange(match(phase,phase_order),match(model,model_order),match(term,env_terms)) %>%
  transmute(Period=period(phase), Term=term_name(term,model), `Primary β`=fmt(Estimate),
    `Primary SE`=fmt(`Std. Error`), `Date RE β`=fmt(date_beta),
    `Date RE SE`=fmt(date_se), `Date RE SD`=fmt(date_RE_SD))

# word tables with fixed widths 
add_table <- function(doc, caption, x, widths, note="", new_page=FALSE, left=2L) {
  if(new_page) doc <- officer::body_add_break(doc)
  doc <- officer::body_add_fpar(doc,officer::fpar(officer::ftext(caption,
    officer::fp_text(font.family="Times New Roman",font.size=10,bold=TRUE))))
  ft <- flextable::flextable(x) %>% flextable::theme_booktabs() %>%
    flextable::font(fontname="Times New Roman",part="all") %>%
    flextable::fontsize(size=9,part="all") %>% flextable::padding(padding=3,part="all") %>%
    flextable::align(align="right",part="all") %>%
    flextable::align(j=seq_len(left),align="left",part="all") %>%
    flextable::width(j=seq_along(widths),width=widths) %>%
    flextable::set_table_properties(layout="fixed",opts_word=list(split=FALSE,repeat_headers=TRUE))
  doc <- flextable::body_add_flextable(doc,ft)
  if(nzchar(note)) doc <- officer::body_add_fpar(doc,officer::fpar(officer::ftext(note,
    officer::fp_text(font.family="Times New Roman",font.size=9))))
  doc
}
doc <- officer::read_docx()
doc <- officer::body_set_default_section(doc,officer::prop_section(
  page_size=officer::page_size(width=8.5,height=11),
  page_margins=officer::page_mar(top=.75,bottom=.75,left=.75,right=.75)))
doc <- add_table(doc,"Table 1. Candidate discrete-time survival GLMMs, ranked by AIC within migration period.",t1,
  c(.9,1.65,.78,.7,.85,1.05,1.07),
  "All models included standardized length at tagging, tagging location (Avalon reference), and an individual random intercept. The baseline includes these covariates only. Temperature is estuarine during emigration and inlet-specific ocean bottom temperature at the offshore 20-m isobath during immigration. CV = five-fold fish-grouped mean held-out log predictive score (higher is better); RE SD = individual random-intercept standard deviation. Emigration: 61 fish, 5,226 at-risk fish-days; immigration: 41 fish, 5,342 at-risk fish-days.")
doc <- add_table(doc,"Table 2. Environmental and fish-length associations with daily migration probability. A. Fixed-effect estimates.",t2,
  c(.9,1.48,1.7,.67,.67,1.58),new_page=TRUE,left=3L)
doc <- add_table(doc,"B. Likelihood-ratio tests against the baseline.",t2_tests,c(.95,1.95,.85,.55,1.35,1.35),
  "β = standardized log-odds coefficient; SE = model-based standard error; CI = percentile interval from 2,000 stratified individual-level bootstrap replicates. The quadratic term is the square of standardized temperature; both temperature terms describe the same immigration model. Holm adjustment is across four environmental tests. Nominal tests and individual bootstrap intervals do not correct shared serial environmental dependence; see Table S2.")
doc <- add_table(doc,"Table 3. Observed and predicted median environmental conditions (P50) associated with migration events.",t3,
  c(.88,1.02,.37,.98,1.42,.97,1.36),
  "n = number of migrating individuals. P50 is the median of the pooled predicted event distribution, conditional on migration within the prediction window, not a daily migration probability of 0.5. CIs are 2,000-replicate individual bootstrap percentile intervals. Day length is sunrise to sunset. Windows: 1 June to 31 December 2024 and 1 January to 1 July 2025.",new_page=TRUE)
doc <- add_table(doc,"Table S1. Complete fixed-effect estimates for the selected migration GLMMs.",s1,
  c(.9,1.48,1.7,.67,.67,1.58),
  "Avalon is the reference tagging location. Intercepts represent Avalon fish at the mean standardized continuous predictors. Coefficients and intervals are defined in Table 2.",new_page=TRUE,left=3L)
doc <- add_table(doc,"Table S2. Predictive checks and sensitivity analyses. A. Event-history checks and individual influence.",s2,
  c(.87,1.38,.69,.76,.76,.75,.9,.89),
  "Dispersion, ACF and date CDF columns are simulation tail areas from 2,000 conditional event histories, not formal goodness-of-fit p-values. ACF = maximum absolute residual autocorrelation across the specified calendar lags. Environmental CDF error = overall pooled predicted versus observed CDF discrepancy. Max. Δβ / SE = largest absolute environmental coefficient change in original SE units after omitting one fish.",new_page=TRUE)
doc <- add_table(doc,"B. Shared calendar-date random-intercept sensitivity.",s2_date,
  c(.9,1.78,.82,.82,.9,.9,.88),
  "Date RE = additional shared date random intercept; missing entries indicate a failed fit. This sensitivity check does not correct serial autocorrelation.")
doc <- add_table(doc,"C. Linear versus quadratic environmental relationships.",s2_tests,
  c(.95,1.95,.85,.55,1.35,1.35),"Holm adjustment is across four linear-versus-quadratic likelihood-ratio tests.")
print(doc,target=file.path(out,"manuscript_tables.docx"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))

# Only advertise a cache after the entire full run completes.
if(!use_cache) {
  cache_hash <- setNames(lapply(c('em','imm'),function(ph) unname(tools::md5sum(file.path(cache_dir,paste0(ph,'_bootstrap_summary.rds'))))),c('em','imm'))
  saveRDS(list(fingerprint=fingerprint,B=B,NQ=NQ,versions=versions,R=R.version.string,cache_hash=cache_hash),manifest_file)

}

