############################################################
# FIGURE 4 REPRODUCTION
#
# Swift et al. Allee-dispersal model
#
# Phase portraits with:
#   - analytic nullclines
#   - vector field
#   - equilibria
#   - stability classification
#
############################################################

pacman::p_load(rootSolve, deSolve, tidyverse, patchwork, here)
here::i_am('R_scripts/createFigures.R')
source('R_scripts/utilities.R')
# fig sizes
w=10; h=8;

############################################################
# FIGURE 1
############################################################
createFigure1 <- function(theta) {
  grid <- expand.grid(
    d12 = seq(0.01,0.4,length.out=100),
    d21 = seq(0.01,0.4,length.out=100)
  )
  countEquilibria <- function(theta,d12,d21){
    eqs <- findEquilibria( theta, d12, d21 )
    return(nrow(eqs))
  }
  grid$n_eq <- mapply(
    countEquilibria,
    theta = theta,
    d12 = grid$d12,
    d21 = grid$d21
  )
  grid$n_eq <- factor( grid$n_eq, levels = c(1,3,5,7,9))
  cols <- c(
    "1" = "#e38d98",
    "3" = "white",
    "5" = "gray75",
    "7" = "gray40",
    "9" = "black"
  )
  lab <- bquote(theta == .(theta))
  ggplot( grid, aes(d12, d21, fill=n_eq) ) +
    geom_raster() +
    scale_fill_manual(
      values = cols,
      drop = FALSE
    ) +
    coord_fixed() +
    theme_classic() +
    theme(text=element_text(size=14), 
          plot.title=element_text(size=10) ) +
    xlab("d12 (dispersal from x to y)") +
    ylab("d21 (dispersal from y to x)") + 
    ggtitle(lab)
}

p1 <- createFigure1(theta = 0.3)
p2 <- createFigure1(theta = 0.55)
p3 <- createFigure1(theta = 0.7)
figure1 <- p1 + p2 + p3 +  
  plot_layout(guides="collect") +
  plot_annotation(tag_levels="a")
figure1
ggsave( filename="figures/Fig1.pdf", plot=figure1, width=w, height=h )
ggsave( filename="figures/Fig1.png", plot=figure1, width=w, height=h, dpi=600 )
ggsave( filename="figures/Fig1.eps", plot=figure1, width=w, height=h, dpi=600 )


############################################################
# FIGURE 2
############################################################
createFigure2 <- function( theta, d12, d21_vec ) {
  df = createBifurcationData(theta, d12, d21_vec)
  lab <- bquote(d[12] == .(d12) * ";" ~ theta == .(theta))
  p = ggplot(df) + 
    geom_point(aes(x=d21, y=x, group=interaction(branch, stability),
                   color=stability, linetype=stability), size=0.2) + 
    scale_color_manual(values=c('gold', 'blue', 'red')) + 
    theme_classic() +
    theme(text=element_text(size=14), 
          plot.title=element_text(size=10)) +
    ylab("patch x population") + 
    xlab('d21 (dispersal from y to x)')  + 
    ggtitle(lab)
}

# FIGURE 2 #################################################
d21_vec = c(1e-8, 5e-7, 1e-7, 1e-6, 1e-5, 1e-4, seq(1e-3, 0.3, by=0.0005))
p1 <- createFigure2(theta = 0.44, d12 = 0.07, d21_vec)
p2 <- createFigure2(theta = 0.50, d12 = 0.07, d21_vec)
p3 <- createFigure2(theta = 0.56, d12 = 0.07, d21_vec)
figure2 <- p1 + p2 + p3 + 
  plot_layout(guides="collect") +
  plot_annotation(tag_levels="a")
figure2
ggsave( "figures/Fig2.pdf", figure2, width=w, height=4 )
ggsave( "figures/Fig2.png", figure2, width=w, height=4, dpi=600 )
ggsave( "figures/Fig2.eps", figure2, width=w, height=4, dpi=600 )


############################################################
# FIGURE 3
############################################################

createFigure3 <- function(theta, d12, d21, basin_n = 120 ){
  message('findEquilibria')
  # find equilibria and classify
  eqs <- findEquilibria( theta, d12, d21 )
  eqs <- calcStability( eqs, theta, d12, d21 )
  print(eqs)
  stable_eqs <- eqs |> filter(stability == "stable")
  saddle_eqs <- eqs |> filter(stability == "saddle")
  
  ##########################################################
  # BASINS
  ##########################################################
  message('basin_grid')
  basin_grid <- createBasinGrid( stable_eqs, theta, d12, d21, basin_n )
  
  ##########################################################
  # STABLE MANIFOLDS
  ##########################################################
  
  message('manifolds')
  manifolds <- list()
  if(nrow(saddle_eqs) > 0){
    for(i in seq_len(nrow(saddle_eqs))){
      manifolds <- c( manifolds,  traceAllManifolds(saddle_eqs, theta, d12, d21, i) )
    }
  }
  manifold_df <- bind_rows(manifolds)
  
  ##########################################################
  # PLOT
  ##########################################################
  message('plotting')
  p <- ggplot() +
  # basin shading
  geom_raster( data = basin_grid, aes(x, y, fill=factor(basin) ) ) +
    scale_fill_manual(
      values = c( "1" = "grey90", "2" = "grey65", "3" = "grey40" ),
      guide = "none"
    )
  # add manifolds if htey exist
  if(nrow(manifold_df) > 0){
    message('adding manifolds')
    p <- p +
      geom_path(
        data = manifold_df,
        aes(x, y, group=branch),
        color = "#9be39b" )
  }
  
  # add equilibria
  message('adding equilibria')
  lab <- bquote(d[12] == .(d12) * ";" ~
                  d[21] == .(d21) * ";" ~
                  theta == .(theta))
  p = p +
    geom_point( data = stable_eqs, aes(x,y), shape = 16, size = 2.5 ) +
    geom_point( data = saddle_eqs, aes(x,y),
      shape = 21, fill = "white", color = "black", 
      stroke = 0.7, size = 2.5 ) +
    theme_classic() +
    theme(text=element_text(size=14), plot.title=element_text(size=10)) +
    ggtitle(lab) + xlab("patch x population") + ylab("patch y population") +
    coord_fixed( xlim = c(-0.1,1.25), ylim = c(-0.1,1.25) )
  return(p)
}

# FIGURE 3 #################################################
p1 <- createFigure3(theta = 0.55, d12 = 0.04, d21 = 0.04)
p2 <- createFigure3(theta = 0.55, d12 = 0.04, d21 = 0.06)
p3 <- createFigure3(theta = 0.55, d12 = 0.04, d21 = 0.08)
p4 <- createFigure3(theta = 0.55, d12 = 0.04, d21 = 0.20)
figure3 <- (p1 + p2) / (p3 + p4) + plot_annotation(tag_levels="a")
figure3
ggsave( "figures/Fig3.pdf", figure3, width=w, height=h )
ggsave( "figures/Fig3.png", figure3, width=w, height=h, dpi=600 )
ggsave( "figures/Fig3.eps", figure3, width=w, height=h, dpi=600 )

############################################################
# FIGURE 4
############################################################
createFigure4 <- function(theta, d12, d21) {
  ##########################################################
  # EIGENVALUES for STABILITY
  ##########################################################
  eqs = findEquilibria(theta, d12, d21)
  eqs = calcStability(eqs, theta, d12, d21)
  
  ##########################################################
  # ANALYTIC NULLCLINES
  ##########################################################
  ncFun = function(p1, p2, nms) {
    cg <- seq( -0.1, 1.25, length.out = 5000 )
    nc <- data.frame( v1 = cg,
                      v2 = ( p1*cg - cg* (1-cg)*  (cg-theta) ) / p2 )
    names(nc) = nms
    return(nc)
  }
  x_nullcline <- ncFun(d12, d21, c('x', 'y'))
  y_nullcline <- ncFun(d21, d12, c('y', 'x'))
  
  ##########################################################
  # VECTOR FIELD CREATION
  ##########################################################
  # equations
  rhs <- function(x,y){
    dx <- x*(1-x)*(x-theta) + d21*y - d12*x
    dy <- y*(1-y)*(y-theta) - d21*y + d12*x
    return(c(dx,dy))
  }
  rows = seq(-0.05, 1.25, length.out = 25)
  field_grid <- expand.grid( x = rows, y = rows )
  vf <- field_grid |> rowwise() |>
    mutate( dx = rhs(x,y)[1], dy = rhs(x,y)[2] ) |>
    ungroup()
  mag <- sqrt(vf$dx^2 + vf$dy^2)
  vf$dx <- vf$dx/(mag + 1e-10)
  vf$dy <- vf$dy/(mag + 1e-10)
  
  ##########################################################
  # PLOT
  ##########################################################
  lab <- bquote(d[12] == .(d12) * ";" ~
                  d[21] == .(d21) * ";" ~
                  theta == .(theta))
  p = ggplot() +
    # vector field
    geom_segment( data = vf,
      aes( x = x, y = y, xend = x + 0.03*dx, yend = y + 0.03*dy ),
      color = "grey75", linewidth = 0.20,
      arrow = arrow( length = unit(0.05,"cm"), type = "closed")
    ) +
    # x nullcline (pink)
    geom_path( data = x_nullcline, aes(x,y), color="magenta", linewidth=1.2 ) +
    # y nullcline
    geom_path( data = y_nullcline, aes(x,y), color="orange", linewidth=1.2 ) +
    # stable points
    geom_point( data = eqs |> filter(stability == "stable"), aes(x,y), size=3) +
    # unstable points
    geom_point( data = eqs |> filter(stability != "stable"),
      aes(x,y), shape=21, fill="white", color="black", stroke=0.8, size=2.6) +
    # themes
    theme_classic() +
    theme(text=element_text(size=14), plot.title=element_text(size=10)) +
    ggtitle(lab) + xlab("patch x population") + ylab("patch y population") +
    coord_fixed( xlim = c(-0.1,1.25), ylim = c(-0.1,1.25) )
  p = addTheme(p, d12, d21, theta)
  return(p)
}

# FIGURE 4 #################################################
p1 <- createFigure4(theta = 0.70, d12 = 0.03, d21 = 0.03)
p2 <- createFigure4(theta = 0.70, d12 = 0.03, d21 = 0.05)
p3 <- createFigure4(theta = 0.70, d12 = 0.03,  d21 = 0.065)
p4 <- createFigure4(theta = 0.70, d12 = 0.03, d21 = 0.50)
figure4 <- (p1 + p2) / (p3 + p4) + plot_annotation(tag_levels="a")
figure4
ggsave( "figures/Fig4.pdf", figure4, width=w, height=h )
ggsave( "figures/Fig4.png", figure4, width=w, height=h, dpi=600 )
ggsave( "figures/Fig4.eps", figure4, width=w, height=h, dpi=600 )
