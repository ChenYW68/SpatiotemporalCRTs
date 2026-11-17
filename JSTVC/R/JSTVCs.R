#' Fit the JSTVC model
#'
#' @param Fixed.effect.Data Fixed-effect data objects.
#' @param G.basic.data Grid and basis information.
#' @param center.y Logical; whether to center the response.
#' @param scale.y Logical; whether to scale the response.
#' @param Object Grouping variable used for partitioning or prediction.
#' @param Obj.Seq Sequence index of the selected group.
#' @param CV Logical; whether to perform cross-validation.
#' @param prior Prior specification list.
#' @param Para.List Initial parameter list.
#' @param verbose Logical; whether to print progress messages.
#' @param verbose.VB Logical; whether to print VB-specific progress messages.
#' @param transf.Response Response transformation option.
#' @param save.Predict Logical; whether to save predictions.
#' @param Ne Number of ensemble members.
#' @param cs Spatial tapering range.
#' @param ct Temporal lag parameter.
#' @param n.cores Number of CPU cores to use.
#' @param itMin Minimum number of iterations.
#' @param itMax Maximum number of iterations.
#' @param tol.real Convergence tolerance.
#' @param seed Random seed.
#' @param plot Logical; whether to create plots.
#' @param positive Logical; whether to enforce positivity.
#' @param MCMC Logical; whether to use the MCMC routine.
#' @param RSR Logical; whether to impose orthogonality restriction.
JSTVC <- function(Fixed.effect.Data,
                 G.basic.data,
                 center.y        = FALSE,
                 scale.y         = FALSE,
                 Object          = "ALL",
                 Obj.Seq         = 1,
                 CV              = TRUE,
                 prior           = NULL,
                 Para.List       = NULL,
                 verbose         = TRUE,
                 verbose.VB      = TRUE,
                 transf.Response = c("normal"),
                 save.Predict    = TRUE,
                 Ne              = 100,
                 cs              = 1e15,
                 ct              = 0,
                 n.cores         = 1,
                 itMin           = 10,
                 itMax           = 50,
                 tol.real        = 0.001,
                 seed            = 1234,
                 plot            = TRUE,
                 positive        = TRUE,
                 MCMC            = FALSE,
                 RSR             = FALSE)
{
  call <- match.call()


  if (is.null(Fixed.effect.Data)) {
    stop("Must provide the data for the response and covariates.\n")
  }
  if (is.null(G.basic.data)) {
    stop("Must provide G.basic.data data.\n")
  }

  res.num <- G.basic.data[[1]]$Grid.infor$summary$res
  Py <- length(Fixed.effect.Data)



  Px <- Pg <- Pr <- sPg <- sPr <- vector()
  Px[1] <- Pr[1] <- Pg[1] <- 0
  for(py in 1:Py){
    Px[py] <- ifelse(is.null(Fixed.effect.Data[[py]]$X_ts), 0,
                     dim(Fixed.effect.Data[[py]]$X_ts)[1])

    Pr[py] <- ifelse(is.null(Fixed.effect.Data[[py]]$R_ts), 0,
                     dim(Fixed.effect.Data[[py]]$R_ts)[1])
    Pg[py] <- ifelse(is.null(Fixed.effect.Data[[py]]$G_ts), 0,
                     dim(Fixed.effect.Data[[py]]$G_ts)[1])
  }
  Px <- max(Px); Pr <- max(Pr); Pg <- max(Pg)

  sPg[1] <- sPr[1] <- 0
  for(py in 1:Py){

    sPg[py] <- ifelse(is.null(Fixed.effect.Data[[py]]$sG_ts), 0,
                      dim(Fixed.effect.Data[[py]]$sG_ts)[1])
    sPr[py] <- ifelse(is.null(Fixed.effect.Data[[py]]$sR_ts), 0,
                      dim(Fixed.effect.Data[[py]]$sR_ts)[1])
  }




  Phi.v.min.max <- rep(NA, 2)
  Phi.v <- rep(NA, 3)



  if(Pr > 0){
    for(py in 1:Py){
      Name <- dimnames(Fixed.effect.Data[[py]]$R_ts)[[1]]
      for(p in 1:Pr){
        prior[[names(Fixed.effect.Data)[[py]]]]$s.RF[[Name[p]]] <- prior[[names(Fixed.effect.Data)[[py]]]]$s.RF[["Initial"]]
        Para.List[[names(Fixed.effect.Data)[[py]]]]$s.RF[[Name[p]]] <- Para.List[[names(Fixed.effect.Data)[[py]]]]$s.RF[["Initial"]]
      }
    }
  }

  for(py in 1:Py){
    if(sPr[py] > 0){
        Name <- dimnames(Fixed.effect.Data[[py]]$sR_ts)[[1]]
        for(p in 1:Pr){
          prior[[names(Fixed.effect.Data)[[py]]]]$s.RF[[paste0(names(Fixed.effect.Data)[py], ".", )]] <- prior[[names(Fixed.effect.Data)[[py]]]]$s.RF[["Initial"]]
          Para.List[[names(Fixed.effect.Data)[[py]]]]$s.RF[[paste0(names(Fixed.effect.Data)[py], ".", Name[p])]] <- Para.List[[names(Fixed.effect.Data)[[py]]]]$s.RF[["Initial"]]
        }
      }
  }


  if(Pg > 0){
    for(py in 1:Py){
      Name <- dimnames(Fixed.effect.Data[[py]]$G_ts)[[1]]
      for(p in 1:Pg){
        prior[[names(Fixed.effect.Data)[[py]]]]$st.RF[[Name[p]]] <- prior[[names(Fixed.effect.Data)[[py]]]]$st.RF[["Initial"]]
        Para.List[[names(Fixed.effect.Data)[[py]]]]$st.RF[[Name[p]]] <- Para.List[[names(Fixed.effect.Data)[[py]]]]$st.RF[["Initial"]]
      }
      Para.List[[names(Fixed.effect.Data)[[py]]]]$st.RF[["Initial"]] <- NULL
    }
  }

  for(py in 1:Py){
    if(sPg[py] > 0){
      Name <- dimnames(Fixed.effect.Data[[py]]$sG_ts)[[1]]
      for(p in 1:sPg[py]){
        prior[[names(Fixed.effect.Data)[[py]]]]$st.sRF[[paste0(names(Fixed.effect.Data)[py], ".", Name[p])]] <- prior[[names(Fixed.effect.Data)[[py]]]]$st.sRF[["Initial"]]
        Para.List[[names(Fixed.effect.Data)[[py]]]]$st.sRF[[paste0(names(Fixed.effect.Data)[py], ".", Name[p])]] <- Para.List[[names(Fixed.effect.Data)[[py]]]]$st.sRF[["Initial"]]
      }
      Para.List[[names(Fixed.effect.Data)[[py]]]]$st.sRF[["Initial"]] <- prior[[names(Fixed.effect.Data)[[py]]]]$st.sRF[["Initial"]] <- NULL
    }
  }
  for(py in 1:Py){
    if(is.null(Para.List[[names(Fixed.effect.Data)[[py]]]]$beta$mu.beta)){
      Para.List[[names(Fixed.effect.Data)[[py]]]]$beta$mu.beta <- matrix(NA, nrow = Px, ncol = 1)
    }else{
      Para.List[[names(Fixed.effect.Data)[[py]]]]$beta$mu.beta <- matrix(Para.List[[names(Fixed.effect.Data)[[py]]]]$beta$mu.beta, ncol = 1)
    }
    rownames(Para.List[[names(Fixed.effect.Data)[[py]]]]$beta$mu.beta) <- dimnames(Fixed.effect.Data[[py]]$X_ts)[[1]]



  }


  if (!CV) {
    data <- list()
    for(py in 1:length(Fixed.effect.Data)){
      if(py == 1){
        index.y <-  1:dim(Fixed.effect.Data[[py]]$Y_ts)[2]
      }else{
        index.y <-  (max(data[[py - 1]]$index.y) + 1):(dim(Fixed.effect.Data[[py]]$Y_ts)[2] + max(data[[py - 1]]$index.y))
      }
      ini.Miss_ts <- NULL
      if(!is.null(Fixed.effect.Data[[py]]$ini.Miss_ts)){
        ini.Miss_ts <- Fixed.effect.Data[[py]]$ini.Miss_ts
      }

      data[[py]] <- list(
        Y_ts                    = Fixed.effect.Data[[py]]$Y_ts,
        ini.Miss_ts             = ini.Miss_ts,
        X_ts                    = Fixed.effect.Data[[py]]$X_ts,
        R_ts                    = Fixed.effect.Data[[py]]$R_ts,
        G_ts                    = Fixed.effect.Data[[py]]$G_ts,
        sG_ts                   =  Fixed.effect.Data[[py]]$sG_ts,
        spCoordinates           = unique(G.basic.data[[py]]$Pred.coords),
        Hs                      = spam::as.spam(as.matrix(G.basic.data[[py]]$Grid.infor$Hs)),
        As                      = spam::as.spam(as.matrix(G.basic.data[[py]]$Grid.infor$Hs)),
        Grid.infor              = G.basic.data[[py]]$Grid.infor,
        Hdist                   = G.basic.data[[py]]$Grid.infor$summary$Hdist,
        Nt                      = dim(Fixed.effect.Data[[py]]$Y_ts)[1],
        n                       = dim(Fixed.effect.Data[[py]]$Y_ts)[2],
        nPy                     = py,
        Px                      = ifelse(!is.null(Fixed.effect.Data[[py]]$X_ts),  dim(Fixed.effect.Data[[py]]$X_ts)[[1]], 0),
        Pr                      = ifelse(!is.null(Fixed.effect.Data[[py]]$R_ts), dim(Fixed.effect.Data[[py]]$R_ts)[[1]], 0),
        Pg                      = ifelse(!is.null(Fixed.effect.Data[[py]]$G_ts), dim(Fixed.effect.Data[[py]]$G_ts)[[1]], 0),
        sPr                     = ifelse(!is.null(Fixed.effect.Data[[py]]$sR_ts), dim(Fixed.effect.Data[[py]]$sR_ts)[[1]], 0),
        sPg                     = ifelse(!is.null(Fixed.effect.Data[[py]]$sG_ts), dim(Fixed.effect.Data[[py]]$sG_ts)[[1]], 0),
        index.y                 = index.y,
        nKnots                  = sum(G.basic.data[[py]]$Grid.infor$summary$Knots.count),
        mesh                    = G.basic.data[[py]]$mesh,
        Max.Distance.Point.Grid = G.basic.data[[py]]$Max.Distance.Point.Grid,
        Ch                      = G.basic.data[[py]]$Ch,
        Sub.Varying.Ch          = G.basic.data[[py]]$Sub.Varying.Ch)
    }
      names(data) <- names(Fixed.effect.Data)
      cat("Object(dataset): All data are used to fit JSTVCs ...\n")
      CV.Re <- .VB.EnKF(data            = data,
                             test            = NULL,
                             prior           = prior,
                             Para.List       = Para.List,
                             center.y        = center.y,
                             scale.y         = scale.y,
                             Object          = "ALL",
                             save.Predict    = save.Predict,
                             verbose         = verbose,
                             verbose.VB      = verbose.VB,
                             transf.Response = transf.Response,
                             Ne              = Ne,
                             cs              = cs,
                             ct              = ct,
                             n.cores         = n.cores,
                             itMin           = itMin,
                             itMax           = itMax,
                             seed            = seed,
                             tol.real        = tol.real,
                             plot            = plot,
                             positive        = positive,
                             MCMC            = MCMC,
                             RSR             = RSR)
    CV.Re$Call   <- call
    class(CV.Re) <- "JSTVCs"
  }else {
    CV.Re <- list()
    for (num in Obj.Seq) {
      cat("....\n")
      GSD <- Partitioning.Dataset(G.basic.data,
                                  Fixed.effect.Data = Fixed.effect.Data,
                                  Object = Object,
                                  num = num,
                                  siteid = Fixed.effect.Data[[1]]$siteid)
      R <- .VB.EnKF(data            = GSD$train,
                       test            = GSD$test,
                       prior           = prior,
                       Para.List       = Para.List,
                       center.y        = center.y,
                       scale.y         = scale.y,
                       Object          = GSD$Object,
                       verbose         = verbose,
                       verbose.VB      = verbose.VB,
                       transf.Response = transf.Response,
                       Ne              = Ne,
                       save.Predict    = save.Predict,
                       cs              = cs,
                       ct              = ct,
                       n.cores         = n.cores,
                       seed            = seed,
                       itMin           = itMin,
                       itMax           = itMax,
                       tol.real        = tol.real,
                       plot            = plot,
                       positive        = positive,
                       MCMC            = MCMC,
                       RSR             = RSR)
      CV.Re[[num]] <- R
    }
  }
  return(CV.Re)
}
