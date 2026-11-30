
## Function 6. proc_dist
#' @title Compute Procrustes distances
#' 
#' @description 
#' Computes Procrustes distances between two shapes after aligning their x and y coordinates using Generalized Procrustes Analysis (GPA). 
#' If `multi = TRUE`, distances are computed between `shape1` and each element in a list of shapes.
#' 
#' @param shape1 A data frame with two columns (x and y coordinates) defining one shape.
#' @param shape2 Either a data frame (if `multi = FALSE`) or a list of data frames (if `multi = TRUE`) with x and y coordinates.
#' @param multi Logical. If `TRUE`, `shape2` must be a list of shapes, and distances are computed from `shape1` to each element. Default is `FALSE`.
#' 
#' @import Momocs
#' @importFrom vegan procrustes
#' 
#' @return 
#' If `multi = FALSE`, returns a numeric value: the Procrustes distance between `shape1` and `shape2`.  
#' If `multi = TRUE`, returns a numeric vector of distances between `shape1` and each shape in the list.  
#' If the list is named, the result will be a named vector.
#' 
#' @export
proc_dist <- function(shape1, shape2, multi=F){
	
	if (multi == F){
		# Center
		shape1_c <- scale(shape1, scale = FALSE, center = TRUE)
		shape2_c <- scale(shape2, scale = FALSE, center = TRUE)
	
		# Scale to unit size
		shape1_sc <- shape1_c / sqrt(sum(shape1_c^2))
		shape2_sc <- shape2_c / sqrt(sum(shape2_c^2))
	
		# Rotate shape2 for best match
		svd_result <- svd(t(shape1_sc) %*% shape2_sc)
		rotation_matrix <- svd_result$v %*% t(svd_result$u)
		shape2_al <- shape2_sc %*% rotation_matrix

		## Compute Procruistes distance
		p_dist <- sqrt(procrustes(shape1_sc,shape2_al,scale = TRUE)$ss)
		names(p_dist) <- "Procrustes distance"
		res <- p_dist
	} else if (multi == T){

		dist_vec <- rep(NA,length(shape2))
		for (i in 1:length(shape2)){
			# Center
			shape1_c <- scale(shape1, scale = FALSE, center = TRUE)
			shape2_c <- scale(as.data.frame(shape2[[i]]), scale = FALSE, center = TRUE)

			# Scale to unit size
			shape1_sc <- shape1_c / sqrt(sum(shape1_c^2))
			shape2_sc <- shape2_c / sqrt(sum(shape2_c^2))
	
			# Rotate shape2 for best match
			svd_result <- svd(t(shape1_sc) %*% shape2_sc)
			rotation_matrix <- svd_result$v %*% t(svd_result$u)
			shape2_al <- shape2_sc %*% rotation_matrix
			
			## Compute Procruistes distance
			dist_vec[i] <- sqrt(procrustes(shape1_sc,shape2_al,scale = TRUE)$ss)
		}
		
		if (!is.null(names(shape2))){
		names(dist_vec) <- paste0("Procrustes distance to ", names(shape2))
		}
		res <- dist_vec
	}
	return(res)
}

