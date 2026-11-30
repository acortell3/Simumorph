## Function 3. Create morphospace given a series of shapes
#' @title Create morphospace from shape outlines
#' 
#' @description
#' Creates a morphospace from a set of shapes by extracting their amplitude and phase values.
#' Optionally, it can also compute the covariance matrix of these parameters.
#' 
#' @param x A \code{coo} object (from \pkg{Momocs}) containing the shapes.
#' @param expand Logical. Whether to impute new shapes between existing ones. Default is \code{FALSE}.
#' @param mode Character. Only used if \code{expand = TRUE}. Currently supports \code{"mean"} which imputes mean shapes between pairs of shapes. More modes may be added in the future.
#' @param cov.mat Logical. Whether to compute and return the covariance matrix. Default is \code{TRUE}.
#' @param n.harm Integer. Number of harmonics to use.
#' @param type.names Optional character vector with type names for each shape (length must match \code{length(x)}). If provided, these names will label the rows.
#' 
#' @import Momocs
#' @importFrom matrixcalc is.positive.definite
#' @importFrom stats cov
#' @export
#' 
#' @return
#' If \code{cov.mat = FALSE}, returns a list with:
#' \item{Fourier_parameters}{Fourier parameters of \code{x}.}
#' \item{amp_phase}{Data frame with amplitudes and phases for each shape.}
#' 
#' If \code{cov.mat = TRUE}, returns a list with the above plus:
#' \item{covariance_matrix}{Covariance matrix of the amplitude and phase values.}
morphospace <- function(x,expand = F, mode = "mean", cov.mat = T, n.harm, type.names = NULL){
	## Extract parameters from outlines. To avoid flipping shapes, align before through the x axis (coo_alignxax) and set normalisation to false
	morpho_pars <- efourier(coo_center(coo_scale(coo_alignxax(x))),nb.h = n.harm, norm = F, start = T)

	expanded_ms <- list()
	
	if (expand == T){
		mat_index <- 1 ## Need this to populate the matrix
		for (i in 1:length(x)){
			for (j in i:length(x)){
				shape <- apply(cbind(morpho_pars[i],morpho_pars[j]),1,mean)
				expanded_ms[[mat_index]] <- shape
				mat_index <- mat_index + 1
			}
		}
	} else {
		for (i in 1:length(x)){
			expanded_ms[[i]] <- morpho_pars[i]
		}
	}

	## Extract parameters without constants
	par_vals <- sapply(expanded_ms,function(x) unlist(x))[c(0:n.harm*4),]
	par_vals <- sapply(expanded_ms,function(x) unlist(x))
	
	# Create covariance matrix for amplitude and phase
	# Create vector for column names
	A_names <- c()
	Phi_names <- c()
	for (i in 1:n.harm){
		As <- c(paste0("Ax",i),paste0("Ay",i))
		Phis <- c(paste0("Phix",i),paste0("Phiy",i))

		A_names <- append(A_names,As)
		Phi_names <- append(Phi_names,Phis)
	}

	c_names <- c(A_names,Phi_names)
	
	# Vector for rownames (if types have been specified)
	if (expand == T && !is.null(type.names)){
		## Create rownames for amp_pha_mat
		names_apm <- rep(NA,length(expanded_ms))
		
		index <- 1
		for (i in 1:length(x)){
			for (j in i:length(x)){
				names_apm[index] <- paste0(type.names[i],"_m_",type.names[j])
				index <- index + 1
			}
		}
		type.names <- names_apm
	}

	## Prepare data frame to store amplitude and phase
	amp_pha_mat <- as.data.frame(matrix(0, nrow = length(expanded_ms), ncol = length(c_names), dimnames = list(type.names,c_names)))
n.harm
	## Create list for looping distributing amps and phases
	harms <- vector("list",n.harm)
	for (i in 1:n.harm){
		harms[[i]] <- t(par_vals[c(i,i+n.harm,i+n.harm*2,i+n.harm*3),])
	}	

	## Populate with amplitudes
	index <- 1 ## I need this for correspondence between list and matrix elements
	for (i in 1:length(harms)){
		amp_pha_mat[,index] <- amplitude(harms[[i]], coordinate = "x")
		index <- index + 1
		amp_pha_mat[,index] <- amplitude(harms[[i]], coordinate = "y")
		index <- index + 1	
	}
	
	## Populate with phases
	index <- (ncol(amp_pha_mat)/2)+1 ## I need this for correspondence between list and matrix elements
	for (i in 1:length(harms)){
		amp_pha_mat[,index] <- phase(harms[[i]], coordinate = "x")
		index <- index + 1
		amp_pha_mat[,index] <- phase(harms[[i]], coordinate = "y")
		index <- index + 1	
	}
		
	if (cov.mat == T){
		## Create covariance matrix
		amp_pha_cov <- cov(amp_pha_mat)
		
		if (!isTRUE(is.positive.definite(amp_pha_cov))){
			warning("The covariance matrix is not positive definite. This will likely give you problems further down the line. Consider expanding your morphospace.")
		}

		return(list(morpho_pars,amp_pha_mat,amp_pha_cov))
	} else {
		return(list(morpho_pars,amp_pha_mat))
	}
}


