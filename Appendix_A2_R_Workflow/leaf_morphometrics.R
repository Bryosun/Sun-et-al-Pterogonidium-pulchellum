# Leaf morphometrics in R, v0.2.0 (vertical image-axis version).
# LL is vertical height; LW is the greatest horizontal outer span.
# No rotation; all widths and slopes use the original image axes.
# Input: single-page TIFF, separated leaves apex-up on white, one or more rows.
# Coordinates: original pixel centers, x right, y down, origin (0,0).
# Dependencies: tiff, EBImage. No Python or manual tracing required for this script.
# See README for installation and run_sun2954.R for an example.

section_edges <- function(contour, at) {
  a <- contour[-nrow(contour), , drop = FALSE]
  b <- contour[-1L, , drop = FALSE]
  hit <- (a[,2] > at) != (b[,2] > at)
  if (sum(hit) < 2L) return(c(left = NA_real_, right = NA_real_, intervals = 0))
  a <- a[hit,,drop=FALSE]; b <- b[hit,,drop=FALSE]
  x <- a[,1] + (at-a[,2])/(b[,2]-a[,2])*(b[,1]-a[,1])
  c(left=min(x), right=max(x), intervals=length(x)/2)
}

cross_sections <- function(contour, at) {
  # Half-open intersections give intervals; vertices on the station are
  # included in the outer span so horizontal edges and tangencies are retained.
  a <- contour[-nrow(contour),,drop=FALSE]
  b <- contour[-1L,,drop=FALSE]
  dx <- b[,1]-a[,1]; dy <- b[,2]-a[,2]
  v <- vapply(at, function(y) {
    h <- (a[,2] > y) != (b[,2] > y)
    x <- a[h,1]+(y-a[h,2])/dy[h]*dx[h]
    on <- abs(a[,2]-y) <= 1e-9
    span <- c(x,a[on,1])
    if (!length(span)) return(c(NA_real_,NA_real_,0))
    c(min(span),max(span),length(x)/2)
  }, numeric(3))
  out <- t(v); colnames(out) <- c("left","right","intervals"); out
}

read_plate <- function(path) {
  pages <- tiff::readTIFF(path, native=FALSE, all=TRUE, convert=TRUE)
  if (length(pages)!=1L) stop("Use a single-page TIFF.")
  a <- pages[[1L]]; d <- dim(a)
  if (length(d)==2L) {
    rgb <- array(rep(a,3L),dim=c(d,3L))
  } else if (length(d)==3L && d[3L] %in% c(3L,4L)) {
    rgb <- a[,,1:3,drop=FALSE]
    if (d[3L]==4L) for (ch in 1:3) rgb[,,ch] <- rgb[,,ch]*a[,,4L]+(1-a[,,4L])
  } else stop("Unsupported TIFF channel layout. Export an 8-bit RGB TIFF.")
  if (any(!is.finite(rgb))) stop("Non-finite TIFF intensities.")
  rgb[] <- pmax(0,pmin(1,rgb))
  rgb
}

segment_leaves <- function(rgb, threshold, min_area, n_rows, leaves_per_row) {
  h <- dim(rgb)[1]; w <- dim(rgb)[2]
  foreground <- (255L-pmin(round(255*rgb[,,1]), round(255*rgb[,,2]), round(255*rgb[,,3]))) >= threshold
  # EBImage uses x-by-y coordinates; transpose from TIFF row-by-column order.
  labs <- t(as.matrix(EBImage::bwlabel(t(foreground*1L))))
  sizes <- tabulate(as.integer(labs)+1L)
  keep <- which(sizes >= min_area)-1L; keep <- keep[keep>0L]
  if (length(keep)!=n_rows*leaves_per_row) stop(sprintf(
    "Detected %d objects; expected %d. Inspect TIFF (touching leaves, scale bar, debris) or adjust threshold/min_area.",
    length(keep), n_rows*leaves_per_row))
  objects <- lapply(keep,function(id) {
    ix <- which(labs==id,arr.ind=TRUE)
    rr <- range(ix[,1]); cc <- range(ix[,2]);
    if (rr[1]==1L || rr[2]==h || cc[1]==1L || cc[2]==w) stop("A leaf touches the image edge. Add white margins.")
    sub <- labs[seq.int(rr[1],rr[2]),seq.int(cc[1],cc[2]),drop=FALSE]==id
    filled <- t(as.matrix(EBImage::fillHull(t(sub*1L))))>0
    padded <- matrix(0,nrow(filled)+2L,ncol(filled)+2L)
    padded[seq_len(nrow(filled))+1L,seq_len(ncol(filled))+1L] <- filled
    # Pixel-centred half-intensity contour; contourLines expects z[x,y].
    curves <- grDevices::contourLines(x=seq.int(cc[1]-2L,cc[2]),
              y=seq.int(rr[1]-2L,rr[2]),z=t(padded),levels=0.5)
    if (length(curves)!=1L) stop(sprintf("Object %d does not have one contour; inspect its mask.",id))
    contour <- cbind(x=curves[[1]]$x,y=curves[[1]]$y)
    if (max(abs(contour[1,]-contour[nrow(contour),]))>1e-7) stop("Open contour encountered.")
    contour[nrow(contour),] <- contour[1,]
    list(id=id, rr=rr, cc=cc, filled=filled, contour=contour)
  })
  objects <- objects[order(vapply(objects,function(o) mean(o$rr),numeric(1)))]
  groups <- vector("list",n_rows); prev <- 0
  for (r in seq_len(n_rows)) {
    idx <- (r-1L)*leaves_per_row+seq_len(leaves_per_row)
    members <- objects[idx]
    lo <- min(vapply(members,function(o) o$rr[1],numeric(1)))
    hi <- max(vapply(members,function(o) o$rr[2],numeric(1)))
    if (lo<=prev) stop("Rows overlap vertically. Separate them by a white gap.")
    prev <- hi
    groups[[r]] <- members[order(vapply(members,function(o) mean(o$cc),numeric(1)))]
  }
  groups
}

estimate_landmarks <- function(o) {
  # Automatic convention: uppermost and lowermost contour levels.
  # x of the basal band is only a horizontal registration reference.
  ix <- which(o$filled,arr.ind=TRUE); h <- nrow(o$filled)
  tip <- ix[ix[,1]-1L <= max(1,round(0.01*h)),,drop=FALSE]
  tx <- o$cc[1]-1 + median(tip[,2]-1L)
  top <- o$contour[o$contour[,2]==min(o$contour[,2]),,drop=FALSE]
  apex <- top[which.min(abs(top[,1]-tx)),]
  basal <- ix[ix[,1]-1L >= h-max(2,round(0.05*h)),,drop=FALSE]
  bx <- o$cc[1]-1 + median(basal[,2]-1L)
  list(base=c(bx,max(o$contour[,2])),apex=unname(apex))
}

measure_leaf <- function(contour,base,apex,n_sections) {
  # Original image axes: x increases rightward; image y increases downward.
  # u is horizontal displacement from the basal reference; v increases upward.
  ll <- base[2]-apex[2]
  if (!is.finite(ll) || ll<2) stop("Invalid vertical basal/apical levels.")
  yr <- range(contour[,2])
  if (apex[2] < yr[1]-1e-9 || base[2] > yr[2]+1e-9)
    stop("Basal/apical levels fall outside the leaf contour.")
  aligned <- cbind(x=contour[,1]-base[1],y=base[2]-contour[,2])
  # Include all contour-vertex heights as well as a <=0.5-pixel grid.
  # This captures maxima at corners of the piecewise-linear contour.
  vertices <- aligned[,2]
  grid <- sort(unique(c(seq(0,ll,length.out=ceiling(2*ll)+1L),
                         vertices[vertices>=0 & vertices<=ll])))
  edges <- cross_sections(aligned,grid); widths <- edges[,2]-edges[,1]
  if (!any(is.finite(widths))) stop("No valid widths.")
  lw <- max(widths,na.rm=TRUE)
  # For an exact tie (within numerical tolerance), take the basal-most station.
  peak <- which(is.finite(widths) & abs(widths-lw)<=1e-9)[1L]
  wp <- grid[peak]
  near <- grid[is.finite(widths)&widths>=lw-1]
  max_line <- cbind(x=edges[peak,1:2]+base[1],y=rep(base[2]-wp,2L))
  bins <- (seq_len(n_sections)-0.5)/n_sections
  sec <- cross_sections(aligned,bins*ll); sw <- sec[,2]-sec[,1]
  if (any(!is.finite(sw))) stop("A requested horizontal section misses the contour.")
  t <- seq(0,1,length.out=101L)
  sides <- cross_sections(aligned,t*ll)[,1:2,drop=FALSE]
  if (any(!is.finite(sides))) stop("Incomplete normalized outline; check basal/apical levels.")
  # Preserve the actual horizontal positions of both endpoints; no artificial
  # recentering of the apex. The closed envelope uses the outermost span.
  sides <- sides/ll
  outline <- cbind(x=c(sides[,1],rev(sides[,2]),sides[1,1]),
                   y=c(t,rev(t),t[1]))
  list(ll=ll,lw=lw,wp=wp,near=range(near)/ll,intervals=edges[peak,3],
       max_line=max_line,bins=bins,sections=sec,sw=sw,outline=outline,
       fallback=FALSE)
}

read_landmarks <- function(path) {
  cols <- c("leaf_id","base_x_px","base_y_px","apex_x_px","apex_y_px")
  if (is.null(path)) return(setNames(data.frame(matrix(nrow=0,ncol=5)),cols))
  d <- read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  if (!all(cols %in% names(d)) || anyDuplicated(d$leaf_id) || anyNA(d$leaf_id) || any(!nzchar(d$leaf_id))) stop("Invalid landmarks CSV.")
  for (col in cols[-1]) {
    d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
    if (any(!is.finite(d[[col]]))) stop("Invalid landmark coordinates.")
  }
  d[,cols,drop=FALSE]
}

write_qc <- function(rgb,overlays,path) {
  h <- dim(rgb)[1]; w <- dim(rgb)[2]
  grDevices::png(path,width=w,height=h,bg="white")
  on.exit(grDevices::dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i")
  plot.new(); plot.window(xlim=c(-.5,w-.5),ylim=c(h-.5,-.5))
  rasterImage(as.raster(rgb),-.5,h-.5,w-.5,-.5,interpolate=FALSE)
  for (o in overlays) {
    lines(o$contour[,1],o$contour[,2],col="#00756E",lwd=1.5)
    # Vertical projected LL, with a horizontal guide to the actual apex.
    segments(o$base[1],o$base[2],o$base[1],o$apex[2],col="#1360CF",lwd=1.5)
    segments(o$base[1],o$apex[2],o$apex[1],o$apex[2],col="#1360CF",lwd=1.5,lty=2)
    segments(o$base[1]-4,o$base[2],o$base[1]+4,o$base[2],col="#1360CF",lwd=1.5)
    lines(o$max_line[,1],o$max_line[,2],col="#C84E15",lwd=1.5)
    points(c(o$base[1],o$apex[1]),c(o$base[2],o$apex[2]),pch=21,bg=c("#1360CF","#A62075"),col="white",cex=.9)
    text(mean(o$cc)-1,o$rr[2]+8,o$leaf_id,cex=.85,pos=1,offset=0,col="#182335")
  }
}

write_outline_plot <- function(registered,means,row_labels,path) {
  grDevices::pdf(path,width=3.3*length(row_labels),height=5)
  on.exit(grDevices::dev.off())
  par(mfrow=c(1,length(row_labels)),mar=c(4,4,2,1))
  xl <- range(registered$x_over_LL); xl <- c(min(xl[1],-.05),max(xl[2],.05))
  colors <- c("#00756E","#944527","#4B559A")
  for (r in seq_along(row_labels)) {
    d <- registered[registered$row==r,]; m <- means[means$row==r,]
    col <- colors[(r-1L)%%length(colors)+1L]
    plot(NA,xlim=xl,ylim=c(-.025,1.025),asp=1,xlab="Lateral coordinate / LL",ylab="Distance from leaf base / LL",main=sprintf("%s (n = %d)",row_labels[r],length(unique(d$leaf_id))))
    abline(v=0,lty=3,col="grey70")
    for (id in unique(d$leaf_id)) { z <- d[d$leaf_id==id,]; lines(z$x_over_LL,z$y_over_LL,col=adjustcolor(col,alpha.f=.25)) }
    lines(m$x_over_LL,m$y_over_LL,col=col,lwd=2)
  }
}

write_profile_plot <- function(sections,row_labels,unit,path) {
  grDevices::pdf(path,width=8,height=6)
  on.exit(grDevices::dev.off())
  par(mfrow=c(2,1),mar=c(4,4,2,1))
  colors <- rep(c("#00756E","#944527","#4B559A"),length.out=length(row_labels))
  for (variable in c(paste0("width_",unit),"slope_to_next")) {
    vals <- sections[[variable]]
    xcol <- if (variable=="slope_to_next") "slope_pct_from_base" else "center_pct_from_base"
    plot(NA,xlim=c(0,100),ylim=range(vals,finite=TRUE),
         xlab="Distance from base (% LL)",
         ylab=if (variable=="slope_to_next") "Width change / axial distance" else paste0("Width (",unit,")"))
    if (variable=="slope_to_next") abline(h=0,lty=3,col="grey70")
    for (i in seq_along(row_labels)) {
      d <- sections[sections$shoot_order==row_labels[i],]
      for (id in unique(d$leaf_id)) {
        z <- d[d$leaf_id==id,]; z <- z[is.finite(z[[variable]]),]
        lines(z[[xcol]],z[[variable]],col=adjustcolor(colors[i],alpha.f=.2))
      }
      z <- d[is.finite(d[[variable]]),]
      av <- aggregate(z[[variable]],list(position=z[[xcol]]),mean)
      lines(av$position,av$x,col=colors[i],lwd=2)
    }
    legend("topright",legend=row_labels,col=colors,lty=1,lwd=2,bty="n")
  }
}

compare_reference <- function(measurements,reference,out_dir,output_unit) {
  # Study-specific manual reference CSV from rounded Table A1.
  # The legacy Python chord-axis results are intentionally excluded.
  # This is a diagnostic comparison, not a claim of method equivalence.
  if (output_unit!="mm") stop("Reference comparison requires output_unit='mm'.")
  ref <- read.csv(reference,stringsAsFactors=FALSE)
  if (anyDuplicated(ref$leaf_id) || !setequal(ref$leaf_id,measurements$leaf_id)) stop("Reference leaf IDs do not match.")
  ref <- ref[match(measurements$leaf_id,ref$leaf_id),]
  res <- data.frame(leaf_id=measurements$leaf_id,shoot_order=measurements$shoot_order)
  metrics <- c(LL="LL_mm",LW="LW_mm",Wp="Wp_mm",LL_LW="LL_over_LW",reWp="reWp")
  summaries <- list()
  for (metric in names(metrics)) {
    a <- measurements[[metrics[[metric]]]]
    for (method in "manual") {
      b <- ref[[paste0(method,"_",metric)]]
      if (length(b)!=length(a) || any(!is.finite(b))) stop("Missing reference values.")
      diff <- a-b
      res[[paste0("R_",metric)]] <- a; res[[paste0(method,"_",metric)]] <- b
      res[[paste0("R_minus_",method,"_",metric)]] <- diff
      summaries[[length(summaries)+1L]] <- data.frame(reference_method=method,metric=metric,n=length(a),mean_signed_difference=mean(diff),mean_absolute_difference=mean(abs(diff)),max_absolute_difference=max(abs(diff)))
    }
  }
  write.csv(res,file.path(out_dir,"paired_comparison.csv"),row.names=FALSE)
  write.csv(do.call(rbind,summaries),file.path(out_dir,"paired_comparison_summary.csv"),row.names=FALSE)
}

run_leaf_morphometrics <- function(image, output_dir, scale_px, scale_length,
                                  scale_unit="mm", output_unit="mm", n_rows=1L,
                                  leaves_per_row=10L, row_labels=NULL, n_sections=20L,
                                  threshold=12L,min_area=300L, landmarks_csv=NULL,
                                  reference_csv=NULL) {
  for (pkg in c("tiff","EBImage")) if (!requireNamespace(pkg,quietly=TRUE)) stop("Install package ",pkg," (see README).")
  units <- c(nm=1e-6,um=1e-3,mm=1,cm=10)
  if (!scale_unit %in% names(units) || !output_unit %in% names(units)) stop("Units: nm, um, mm, cm.")
  if (length(scale_px)!=1L || length(scale_length)!=1L || any(!is.finite(c(scale_px,scale_length))) || min(scale_px,scale_length)<=0) stop("Invalid scale.")
  ints <- c(n_rows,leaves_per_row,n_sections,threshold,min_area)
  if (any(!is.finite(ints)) || any(ints!=as.integer(ints)) || any(ints<1) || threshold>255 || !n_sections %in% c(10,15,20)) stop("Invalid rows, count, threshold, min_area or sections (10/15/20).")
  if (is.null(row_labels)) row_labels <- sprintf("R%02d",seq_len(n_rows))
  if (length(row_labels)!=n_rows || anyDuplicated(row_labels) || anyNA(row_labels) || any(!nzchar(row_labels))) stop("Supply one unique label per row.")
  if (!file.exists(image)) stop("Image not found: ",image)
  if (file.exists(output_dir)) stop("Output directory already exists; choose a new one.")
  factor <- unname(scale_length*units[[scale_unit]]/scale_px/units[[output_unit]])
  if (!is.finite(factor) || factor<=0) stop("Invalid calibration factor.")
  started <- proc.time()[["elapsed"]]
  rgb <- read_plate(image); groups <- segment_leaves(rgb,threshold,min_area,n_rows,leaves_per_row)
  override <- read_landmarks(landmarks_csv); used <- character()
  metrics <- sections <- raw <- registered <- marks <- overlays <- list()
  for (r in seq_len(n_rows)) for (j in seq_len(leaves_per_row)) {
    o <- groups[[r]][[j]]; id <- sprintf("%s-%02d",row_labels[r],j)
    auto <- estimate_landmarks(o); src <- "auto"
    k <- match(id,override$leaf_id)
    if (!is.na(k)) { auto <- list(base=as.numeric(unlist(override[k,c("base_x_px","base_y_px")])),apex=as.numeric(unlist(override[k,c("apex_x_px","apex_y_px")]))); src <- "manual"; used <- c(used,id) }
    for (pt in list(auto$base,auto$apex)) if (any(!is.finite(pt)) || pt[1]<o$cc[1]-1.5 || pt[1]>o$cc[2]-.5 || pt[2]<o$rr[1]-1.5 || pt[2]>o$rr[2]-.5) stop(id,": invalid landmark outside leaf bounding box.")
    m <- tryCatch(measure_leaf(o$contour,auto$base,auto$apex,n_sections),error=function(e) stop(id,": ",conditionMessage(e),call.=FALSE))
    key <- data.frame(leaf_id=id,row=r,column=j,shoot_order=row_labels[r])
    i <- length(metrics)+1L
    d <- cbind(key,data.frame(LL_px=m$ll,LW_px=m$lw,Wp_px=m$wp,LL=m$ll*factor,LW=m$lw*factor,Wp=m$wp*factor,LL_over_LW=m$ll/m$lw,reWp=m$wp/m$ll,reWp_pct=100*m$wp/m$ll,reWp_within_1px_min_pct=100*m$near[1],reWp_within_1px_max_pct=100*m$near[2],max_width_intervals=m$intervals,base_width_uses_1pct=m$fallback,landmark_source=src))
    names(d)[match(c("LL","LW","Wp"),names(d))] <- paste0(c("LL","LW","Wp"),"_",output_unit)
    metrics[[i]] <- d
    s <- cbind(key[rep(1,n_sections),],data.frame(section=seq_len(n_sections),center_pct_from_base=m$bins*100,center=m$bins*m$ll*factor,width_px=m$sw,width=m$sw*factor,left=m$sections[,1]*factor,right=m$sections[,2]*factor,intersected_intervals=m$sections[,3],width_over_LL=m$sw/m$ll,slope_pct_from_base=c((head(m$bins,-1L)+tail(m$bins,-1L))*50,NA_real_),slope_to_next=c(diff(m$sw)/diff(m$bins*m$ll),NA_real_)))
    names(s)[match(c("center","width","left","right"),names(s))] <- paste0(c("center","width","left","right"),"_",output_unit)
    sections[[i]] <- s
    raw[[i]] <- data.frame(leaf_id=id,point=seq_len(nrow(o$contour)),x_px=o$contour[,1],y_px=o$contour[,2])
    registered[[i]] <- cbind(key[rep(1,nrow(m$outline)),],data.frame(point=seq_len(nrow(m$outline)),x_over_LL=m$outline[,1],y_over_LL=m$outline[,2]))
    marks[[i]] <- data.frame(leaf_id=id,base_x_px=auto$base[1],base_y_px=auto$base[2],apex_x_px=auto$apex[1],apex_y_px=auto$apex[2],source=src)
    overlays[[i]] <- c(o,list(base=auto$base,apex=auto$apex,max_line=m$max_line,leaf_id=id))
    message("Measured ",id)
  }
  if (length(setdiff(override$leaf_id,used))) stop("Unknown leaf IDs in landmarks file: ",paste(setdiff(override$leaf_id,used),collapse=", "))
  metrics <- do.call(rbind,metrics); sections <- do.call(rbind,sections); raw <- do.call(rbind,raw); registered <- do.call(rbind,registered); marks <- do.call(rbind,marks)
  means <- aggregate(cbind(x_over_LL,y_over_LL)~row+shoot_order+point,registered,mean)
  means <- means[order(means$row,means$point),]; means$n_leaves <- leaves_per_row
  summary <- do.call(rbind,lapply(row_labels,function(g) do.call(rbind,lapply(c(paste0(c("LL","LW","Wp"),"_",output_unit),"LL_over_LW","reWp"),function(v) {
    x <- metrics[metrics$shoot_order==g,v]; data.frame(shoot_order=g,metric=v,n=length(x),mean=mean(x),SD=sd(x),CV=sd(x)/mean(x),min=min(x),max=max(x))
  }))))
  parent <- dirname(output_dir); dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  staging <- tempfile("leaf_morphometrics_",tmpdir=parent); dir.create(staging)
  on.exit(unlink(staging,recursive=TRUE),add=TRUE)
  for (nm in c("metrics","sections","raw","registered","means","marks","summary")) {
    names_out <- c(metrics="measurements",sections="sections",raw="contours_px",registered="registered_outlines",means="mean_outlines",marks="landmarks",summary="shoot_order_summary")
    write.csv(get(nm),file.path(staging,paste0(names_out[[nm]],".csv")),row.names=FALSE,na="")
  }
  write_qc(rgb,overlays,file.path(staging,"qc_overlay.png"))
  write_outline_plot(registered,means,row_labels,file.path(staging,"outline_by_row.pdf"))
  write_profile_plot(sections,row_labels,output_unit,file.path(staging,"width_profiles.pdf"))
  if (!is.null(reference_csv)) compare_reference(metrics,reference_csv,staging,output_unit)
  metadata <- list(script_version="0.2.0",status="Vertical-axis implementation; verify against manual measurements",source_file=normalizePath(image),source_md5=unname(tools::md5sum(image)),image_width_px=dim(rgb)[2],image_height_px=dim(rgb)[1],scale_px=scale_px,scale_length=scale_length,scale_unit=scale_unit,output_unit=output_unit,output_unit_per_px=factor,n_rows=n_rows,leaves_per_row=leaves_per_row,row_labels=row_labels,n_sections=n_sections,threshold=threshold,min_area=min_area,landmarks_csv=landmarks_csv,reference_csv=reference_csv,axis="fixed original image vertical axis (no rotation)",base_apex="contour y extrema by default; optional user-defined levels via landmarks_csv",width="outermost horizontal span; basal-most exact tie",outline_registration="horizontal origin at basal reference x; both coordinates divided by vertical LL; no rotation",slope_position="midpoint between consecutive section centers",coordinate_origin="pixel-center zero-based x right y down",elapsed_seconds=proc.time()[["elapsed"]]-started,R=R.version.string,EBImage=as.character(utils::packageVersion("EBImage")),tiff=as.character(utils::packageVersion("tiff")))
  dput(metadata,file=file.path(staging,"run_metadata.R")); capture.output(sessionInfo(),file=file.path(staging,"session_info.txt"))
  if (!file.rename(staging,output_dir)) stop("Could not move results to output directory.")
  message("Completed ",nrow(metrics)," leaves: ",output_dir)
  invisible(list(measurements=metrics,sections=sections,summary=summary))
}

# Geometry-only checks (no packages required).
self_test_geometry <- function() {
  diamond <- rbind(c(0,10),c(2,5),c(0,0),c(-2,5),c(0,10))
  m <- measure_leaf(diamond,c(0,10),c(0,0),20L)
  stopifnot(abs(m$ll-10)<1e-9,abs(m$lw-4)<1e-9,abs(m$wp-5)<1e-9,
            abs(m$wp/m$ll-.5)<1e-9,length(m$sw)==20L,nrow(m$outline)==203L,
            all(m$outline[1,]==m$outline[nrow(m$outline),]))
  # Horizontally shear the diamond: tip 6 px to the right of base.
  # Vertical height, horizontal widths and Wp must remain unchanged;
  # the diagonal chord length would instead be sqrt(136).
  tilted <- diamond; tilted[,1] <- tilted[,1]+0.6*(10-tilted[,2])
  z <- measure_leaf(tilted,c(0,10),c(6,0),20L)
  stopifnot(abs(z$ll-10)<1e-9,abs(z$lw-4)<1e-9,abs(z$wp-5)<1e-9,
            max(abs(z$sw-m$sw))<1e-9,
            abs(z$outline[101L,1]-.6)<1e-9,
            all(abs(z$max_line[,2]-5)<1e-9))
  # A flat base and tip: preserve their horizontal spans; exact ties use base.
  rect <- rbind(c(-2,10),c(2,10),c(2,0),c(-2,0),c(-2,10))
  z <- measure_leaf(rect,c(0,10),c(0,0),10L)
  stopifnot(abs(z$ll-10)<1e-9,abs(z$lw-4)<1e-9,z$wp==0,
            all(abs(z$sw-4)<1e-9))
  message("Vertical-axis geometry self-tests passed.")
  invisible(TRUE)
}
