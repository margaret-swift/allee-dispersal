############################################################
# FIGURE REPRODUCTION
#
# Swift et al. Allee-dispersal model
#
############################################################

pacman::p_load(rootSolve, deSolve, tidyverse, patchwork, here)
here::i_am('R_scripts/utilities.R')

############################################################
# FUNCTIONS
# ############################################################

# x-nullcline:
yOnx <- function(x, theta, d12, d21){ ( d12*x - x*(1-x)*(x-theta) ) / d21 }
# y-nullcline:
xOny <- function(y, theta, d12, d21){ ( d21*y - y*(1-y)*(y-theta) ) / d12 }
findEquilibria = function(theta, d12, d21) {
  # define function to test nullcline intersections
  insectFun <- function(x){ 
    y0 = yOnx(x, theta, d12, d21)
    x0 = xOny(y0, theta, d12, d21)
    return( x - x0) 
  }
  # search over an interval for roots
  xs <- seq( 0, 1.5, length.out = 10000 )
  ys <- sapply(xs, insectFun)
  roots <- c()
  for(i in 1:(length(xs)-1)){
    f1 <- ys[i]; f2 <- ys[i+1];
    if(!is.finite(f1) || !is.finite(f2)) next
    # exact zero
    if(abs(f1) < 1e-10)  roots <- c(roots, xs[i])
    # detect a sign change
    if(f1 * f2 < 0){
      myInt = c( xs[i], xs[i+1] )
      rt <- try( uniroot( insectFun, interval = myInt)$root )
      if(!inherits(rt,"try-error")) roots <- c(roots, rt)
    }
  }
  
  ##########################################################
  # BUILD EQUILIBRIUM TABLE
  ##########################################################
  eqs <- data.frame( x = round(roots, 6), 
                     y = round(yOnx(roots, theta, d12, d21), 6) )
  return(eqs)
}
calcJacobian <- function(x, y, theta, d12, d21){
  # | −d12 + f′(x∗)      d21          |
  # |  d12              −d21 + g′(y∗) |
  jfun = function(m) -3*m^2 + 2*(1+theta)*m - theta
  matrix(
    c( jfun(x) - d12 ,    d21,
       d12           ,    jfun(y) - d21 ),
    nrow = 2, byrow = TRUE
  )
}
calcStability <- function(eqs, theta, d12, d21) {
  for(i in 1:nrow(eqs)){
    lamx <- eqs$x[i]; lamy <- eqs$y[i];
    # grab the real portion of eigenvalues
    eigens <- eigen( calcJacobian(lamx, lamy, theta, d12, d21) )
    reals <- Re( eigens$values )
    # assess stability
    if(all(reals < 0)){ eqs$stability[i] <- "stable"
    } else if(all(reals > 0)){ eqs$stability[i] <- "source"
    } else { eqs$stability[i] <- "saddle" }
  }
  return(eqs)
}

makeOdeFun <- function(theta, d12, d21){
  function(t, state, parms){
    x <- state[1]
    y <- state[2]
    dx <- x*(1-x)*(x-theta) + d21*y - d12*x
    dy <- y*(1-y)*(y-theta) - d21*y + d12*x
    return(list(c(dx,dy)))
  }
}
simulateEndpoint <- function( x0, y0,theta, d12, d21, tmax = 200
){
  out <- ode(
    y = c(x=x0,y=y0),
    # forward integration
    times = seq(0, tmax, by=1),
    func = makeOdeFun(theta,d12,d21),
    parms = NULL
  )
  ep = c(
    x = tail(out[,"x"],1),
    y = tail(out[,"y"],1)
  )
  return(ep)
}
simulateTrajectory <- function( x0, y0, theta, d12, d21, tmax = 100 ){
  out <- ode(
    y = c(x=x0,y=y0),
    # forward integration
    times = seq(0, tmax, by=1),
    func = makeOdeFun(theta,d12,d21),
    parms = NULL
  )
  return(as.data.frame(out))
}
classifyBasin <- function( x0, y0, stable_eqs, theta, d12, d21 ){
  final <- simulateEndpoint( x0,y0,theta,d12,d21 )  
  d <- sqrt( (final["x"]-stable_eqs$x)^2 + (final["y"]-stable_eqs$y)^2 )
  return(which.min(d))
}
createBasinGrid <- function( stable_eqs, theta, d12, d21, n=20 ){
  grid <- expand.grid(
    x = seq(0,1.2,length.out=n),
    y = seq(0,1.2,length.out=n)
  )
  args1 = list( stable_eqs=stable_eqs, 
                theta=theta, d12=d12, d21=d21 )
  grid$basin <- mapply(
    classifyBasin,
    grid$x,
    grid$y,
    MoreArgs = args1
  )
  print(table(grid$basin))
  return(grid)
}
truncateTrajectory <- function(df){
  # failed integration
  if(is.null(df))
    return(data.frame())
  if(!is.data.frame(df))
    return(data.frame())
  req_cols <- c("time","x","y")
  if(!all(req_cols %in% names(df)))
    return(data.frame())
  if(nrow(df) == 0)
    return(data.frame())
  inside <- (
    is.finite(df$x) &
      is.finite(df$y) &
      df$x >= 0 &
      df$x <= 1.2 &
      df$y >= 0 &
      df$y <= 1.2
  )
  if(any(!inside)){
    first_out <- which(!inside)[1]
    if(first_out > 1){
      df <- df[1:(first_out-1),]
    } else {
      df <- df[1,,drop=FALSE]
    }
  }
  df
}
traceManifold <- function( xs, ys, theta, d12, d21, 
                           eig_index, times, manifold_id,
                           eps = 1e-3){
  J <- calcJacobian( xs, ys,theta, d12, d21 )
  eig <- eigen(J)
  
  # stable or unstable - find the real portion and normalize
  v <- Re( eig$vectors[, eig_index] )
  v <- v / sqrt(sum(v^2))

  # perturbations
  start1 <- c(xs,ys) + eps*v
  start2 <- c(xs,ys) - eps*v
  
  # try ODE integration
  odeFun <- makeOdeFun(theta, d12, d21)
  m1 <- try(ode( y=start1, times=times, func=odeFun, parms=NULL), silent=TRUE)
  m2 <- try(ode( y=start2, times=times, func=odeFun, parms=NULL), silent=TRUE)
  
  out <- list()
  if(!inherits(m1,"try-error")){
    m1 <- as.data.frame(m1)
    names(m1) <- c("time","x","y")
    m1 <- truncateTrajectory(m1)
    if(nrow(m1) > 0){
      m1$branch <- paste0(  manifold_id, "_1" )
      out[[length(out)+1]] <- m1
    }
  }
  if(!inherits(m2,"try-error")){
    m2 <- as.data.frame(m2)
    names(m2) <- c("time","x","y")
    m2 <- truncateTrajectory(m2)
    if(nrow(m2) > 0){
      m2$branch <- paste0( manifold_id, "_2" )
      out[[length(out)+1]] <- m2
    }
  }
  out
}
traceAllManifolds <- function(saddle_eqs, theta, d12, d21, i, eps = 1e-3 ){
  xs = saddle_eqs$x[i]
  ys = saddle_eqs$y[i]
  eig <- eigen( calcJacobian( xs, ys, theta, d12, d21 ) )
  stable_index <- which(Re(eig$values) < 0)
  unstable_index <- which(Re(eig$values) > 0)
  sm = NULL; usm = NULL
  if(length(stable_index)!=0) {
    message('tracing stable manifolds...')
    sm = traceManifold(
      xs, ys,
      theta, d12, d21,
      eig_index = stable_index[1],
      times = seq(0,-100,by=-0.05),
      manifold_id=paste0('stable_', i),
      eps = eps
    )
  }
  if (length(unstable_index)!=0) {
    message('tracing UNstable manifolds...')
    usm = traceManifold(
      xs, ys,
      theta, d12, d21,
      eig_index = unstable_index[1],
      times = seq(0,100,by=0.05),
      manifold_id=paste0('unstable_', i),
      eps = eps
    )
  }
  return(c(sm, usm))
}
createBifurcationData <- function( theta, d12, d21_vec ){
  out <- list()
  for(i in 1:length(d21_vec)){
    d21 = d21_vec[i]
    eqs <- findEquilibria(theta, d12, d21)
    eqs <- calcStability(eqs, theta, d12, d21) |> arrange(x)
    eqs$d21 <- d21
    eqs$branch <- seq_len(nrow(eqs))
    out[[i]] <- eqs
  }
  return(bind_rows(out))
}
