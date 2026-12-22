########These are the subfunctions for the scores 
is_included <- function(g1, g2) {
  
  e1 <- as_edgelist(g1, names = FALSE)
  e2 <- as_edgelist(g2, names = FALSE)
  
  e1 <- t(apply(e1, 1, sort))
  e2 <- t(apply(e2, 1, sort))
  
  s1 <- apply(e1, 1, paste, collapse = "-")
  s2 <- apply(e2, 1, paste, collapse = "-")
  
  1 - as.integer(all(s2 %in% s1))
}

SHD <- function(g1 , g2){
  g_inter <- intersection(g1, g2)
  n_intersect <- gsize(g_inter)           # number of edges in the intersection
  
  # 1b) Union graph
  gu <- graph.union(g1 , g2)
  n_union     <- gsize(gu)
  if (n_union > 0)
  {SHD <- 1 -  (n_intersect / n_union) }
  else{
    SHD <- 0 
  }
  return (SHD)
}

EDS <- function(L1, L2) {
  
  s1 <- sapply(L1, function(x) paste(sort(x), collapse = ","))
  s2 <- sapply(L2, function(x) paste(sort(x), collapse = ","))
  
  inters <- intersect(s1, s2)
  uni <- union(s1, s2)
  
  1 - length(inters) / length(uni)
}

SRR <- function(g1, g2) {
  # Get edgelists as numeric matrices (ignores string names, uses vertex IDs 1:20)
  e1 <- as_edgelist(g1, names = FALSE)
  e2 <- as_edgelist(g2, names = FALSE)
  
  # Sort vertices within each edge numerically
  e1 <- t(apply(e1, 1, sort))
  e2 <- t(apply(e2, 1, sort))
  
  # Convert edges to strings
  s1 <- apply(e1, 1, paste, collapse = "-")
  s2 <- apply(e2, 1, paste, collapse = "-")
  
  # Return 0 if sets are identical, 1 if they differ
  1 - as.integer(setequal(s1, s2))
}

SRR_EDS <- function(L1, L2) {
  
  s1 <- sapply(L1, function(x) paste(sort(x), collapse = ","))
  s2 <- sapply(L2, function(x) paste(sort(x), collapse = ","))
  
 1 -   as.integer(setequal(s1, s2))
}


normalize_forest <- function(graph, n_vertices = d) {
  
  # 1. Extract edges (numeric indices)
  edges <- as_edgelist(graph, names = FALSE)
  
  # 2. Build empty graph with full vertex set first (IMPORTANT STEP)
  forest_graph <- make_empty_graph(n = n_vertices, directed = FALSE)
  
  # 3. Add edges
  forest_graph <- add_edges(forest_graph, t(edges))
  
  # 4. Ensure names are 1..n_vertices
  V(forest_graph)$name <- as.character(seq_len(n_vertices))
  
  # 5. Labels same as your pipeline
  V(forest_graph)$label <- V(forest_graph)$name
  
  return(forest_graph)
}

Construct_list_TreesWeights <- function(forest , vec_weights , d){
  forest_graph <- normalize_forest(forest , d)
  E(forest_graph)$weight <- vec_weights
  trees <- get_trees(forest_graph)
  
  weights <- lapply(trees, function(t) {
    data.frame(
      edge = as_edgelist(t),
      weight = E(t)$weight
    )
  })
  vec_a <- list()
  num_nonsinglteon_comps <- 0 
  for(k in 1 : length(trees)){
    if (length(trees[[k]]) > 1  )
    { 
      num_nonsinglteon_comps <- num_nonsinglteon_comps + 1
      vec_a[[num_nonsinglteon_comps]] <- weights[[k]]$weight
    }
  }
  list_ForestWeight <- list("Trees" = trees , "Weights" = vec_a)
}


extr_directions_forest <- function(trees, vec_a){
  num_non_isol_comp <- 0
  list_simu_trees <- list() 
  extreme_dir <- list()
  for(k in 1:length(trees)){
    if(length(trees[[k]]) ==1 ) { extreme_dir[[length(extreme_dir) + 1]] <-  as.numeric(V(trees[[k]])$name) }
    else{
      num_non_isol_comp <- num_non_isol_comp + 1
      extr_dir_tree_k <- coeff_matrix_construction(trees[[k]] , vec_a[[num_non_isol_comp]])$'extreme_directions'
      extreme_dir <- c(extreme_dir , extr_dir_tree_k)
    }
  } 
  return(extreme_dir)
}


#These are the subfunctions for the minimization process 


wrapp_emst <- function(data , p ){
  Y <- data2mpareto(data = data , p = p)
  emst_fit <- emst(data= Y , method = "vario")
  return(emst_fit$graph)
}


stdf_HR <- function(x , Gamma){
  cdf1 <- pnorm( log(x[1]/x[2])+ Gamma/2 , sd= sqrt(Gamma) )
  cdf2 <- pnorm( log(x[2]/x[1])+ Gamma/2 , sd= sqrt(Gamma) ) 
  result <- x[1]*cdf1 + x[2]*cdf2
  return(result)
}

stdf_mix_HR <- function(x , a, result_HR){ 
  result <- (1-a)*sum(x) + a*result_HR
  return(result)
}
stdf_HR_r <- function(x , r){
  cdf1 <- pnorm((1/r) + (1/2)*r*log(x[1]/x[2]))
  cdf2 <- pnorm((1/r) + (1/2)*r*log(x[2]/x[1]))
  result <- x[1]*cdf1 + x[2]*cdf2  
  return(result)
}



loss_function <- function(Gamma , a ,   w , grid, q , lambda , pen_exp) {
  if (Gamma < 0) {
    return(10^16)  # Penalty for invalid Gamma
  }
  HR_grid <- apply( grid , 1 , function(x) stdf_HR(x, Gamma = Gamma) )
  interm_vec <- sapply(1:q, function(m) (w[m] - stdf_mix_HR(grid[m, ], a, HR_grid[m]))^2)
  result <- sum(interm_vec) + lambda * (  (a)^(pen_exp) + (1-a)^(pen_exp) )^(1/pen_exp) 
  return(result)
}


minimization <- function(start , w , grid , q , lambda , pen_exp) {
  loss_wrapper <- function(theta) {
    a <- theta[1]
    Gamma <- theta[2]
    result <- loss_function(Gamma , a ,  w , grid , q , lambda, pen_exp)
    if (!is.finite(result)) {
      return(10^16)  # Return a large penalty value to handle non-finite values
    }
    return(result)
  }
  result <- optim( start , loss_wrapper , method = "L-BFGS-B" , lower = c(0 , 0.2) , upper = c(1 , 1  )   , control = list('maxit' = 1000) )$par ### simulation study: Gamma in [0.2, 1]
  return(result)
}

estim_within_edge <- function(
    marginal_data,
    lambda_grid,
    grid,
    k,
    start,
    pen_exp,
    cl
) {
  
  worker_fun <- function(lambda) {
    cross_validation(
      data = marginal_data,
      grid = grid,
      lambda = lambda,
      k = k,
      pen_exp = pen_exp,
      start = start
    )
  }
  
  parallel::clusterExport(
    cl,
    c(
      "cross_validation",
      "marginal_data",
      "grid",
      "k",
      "start",
      "pen_exp"
    ),
    envir = environment()
  )
  
  scores <- unlist(
    parallel::parLapply(
      cl,
      lambda_grid,
      worker_fun
    )
  )
  
  lambda_optim <- lambda_grid[which.min(scores)]
  
  cat(
    "Penalization parameter:\n",
    lambda_optim,
    "\nGrid:\n",
    format(lambda_grid, digits = 16),
    "\nScores:\n",
    format(scores, digits = 16),
    "\n"
  )
  
  param_estim(
    marginal_data,
    grid,
    lambda = lambda_optim,
    k = k,
    start = start,
    pen_exp = pen_exp
  )
}

#estim_whithin_edge_cl <- function(marginal_data , lambda_grid , grid , k , start , pen_exp , cl){
#  wrapper_cross_validation <- function(lambda){
#    cross_validation(data = marginal_data , grid = grid , lambda = lambda,  k = k , pen_exp = pen_exp  )  
#  }
#  is_centered <- FALSE
#  while(is_centered == FALSE){
#  scores <- unlist(parLapply(cl, lambda_grid, wrapper_cross_validation))
#  lambda_optim <- lambda_grid[min(which(scores==min(scores)))]
#  if(lambda_optim == min(lambda_grid)){
#  lambda_grid <- lambda_grid * 10^(-1)
#  }
#  else {is_centered <- TRUE}
#  } 
#  print("This is the lambda_grid")
#  print(lambda_grid)
#  estim <- param_estim(marginal_data , grid , lambda=lambda_optim , k , start , pen_exp)
#  return(estim)
#}


#estim_whithin_edge_cl_unbiased <- function(marginal_data , lambda_grid , grid , k , start , pen_exp , cl){
#  wrapper_cross_validation <- function(lambda){
#    cross_validation(data = marginal_data , grid = grid , lambda = lambda,  k = k , pen_exp = pen_exp, start = start  )  
#  }
#  scores <- unlist(parLapply(cl, lambda_grid, wrapper_cross_validation))
#  lambda_optim <- lambda_grid[min(which(scores==min(scores)))]
#  estim <- param_estim(marginal_data , grid , lambda=lambda_optim , k , start , pen_exp)
#  if(estim[1]!=0){
#    estim <- param_estim(marginal_data , grid , 0 , k , estim , pen_exp)
#  }
#  return(estim)
#}


param_estim <- function(data , grid , lambda , k , start , pen_exp){
  q <- nrow(grid)
  R <- apply(data, 2, rank)
  w <- sapply( 1:q, function(m) stdfEmp(R , k , grid[m,]  )  )
  estim <- minimization( start = start , w = w , grid = grid , q = q , lambda = lambda , pen_exp = pen_exp )
  return(estim)
}


construct_symmetric_matrix <- function(vec) {
  # Determine d from the length of vec
  d <- (1 + sqrt(1 + 8 * length(vec))) / 2
  if (d != floor(d)) stop("Vector length is incorrect for a symmetric matrix")
  d <- as.integer(d)
  
  # Initialize d x d matrix with 1s on the diagonal
  mat <- diag(1, d, d)
  
  # Fill the upper triangle row by row
  index <- 1
  for (i in 1:(d-1)) {
    for (j in (i+1):d) {
      mat[i, j] <- vec[index]
      index <- index + 1
    }
  }
  
  # Make the matrix symmetric
  mat[lower.tri(mat)] <- t(mat)[lower.tri(mat)]
  
  return(mat)
}



cross_validation <- function(data , grid , lambda , k  , num_class=10 , pen_exp , start = start ){
  q <- nrow(grid)
  N <- nrow(data)
  start <- start
  checkN <- N %% num_class
  if(checkN > 0){   
    N <- N - checkN
    cat("Warning: sample size N has been reduced to", N,"\n" )
  }
  CV <- vector(length = num_class)
  for(class_k in 1:num_class){
    low <- ((class_k-1)*(N/num_class)+1)
    up <- (class_k*(N/num_class))
    data_train<-data[-c(low:up),]
    data_test<-data[c(low:up),]
    R_train<-apply(data_train,2,rank)
    R_test<-apply(data_test,2,rank)
    W_train <- sapply(1:q, function(m) stdfEmp(R_train, k = (1-1/num_class)*k, grid[m,]))
    W_test  <- sapply(1:q, function(m) stdfEmp(R_test, k = (1/num_class)*k, grid[m,]))
    estim <- minimization( start = start , w = W_train , grid = grid , q = q , lambda = lambda , pen_exp = pen_exp )
    CV[class_k] <- loss_function(estim[2] , estim[1] ,  W_test , grid , q , lambda = 0 , pen_exp = pen_exp)
  }
  return(mean(CV))
}



main <- function(data , grid , lambda_grid , k , start  , pen_exp , cl , estim_tree){
  estim_forest <- estim_tree
  edges <- as_edgelist(estim_tree)
  wrap_estim_within_edge <- function(edge){
    marginal_data <- data[,edge]
    estim <- estim_within_edge(marginal_data  , lambda_grid , grid , k , start , pen_exp , cl)
    return(estim)
  }
  estim_par <- t(apply( edges , 1 , wrap_estim_within_edge )  )
  for( i in 1 : nrow(estim_par)){
    if(estim_par[i,1] == 0){
      estim_forest <- delete_edges(estim_forest, E(estim_forest, P = edges[i,]))
    }
    if(estim_par[i,1] != 0   & estim_par[i,1] != 1 ){
      marginal_data <- data[,edges[i,]]
      estim_par[i,] <-  param_estim (marginal_data , grid , lambda=0 , k , start=estim_par[i,] , pen_exp =pen_exp)
    }
  }
  result_list <- list("estimated tree" = estim_tree , "estimated parameters" = estim_par , "estimated forest" = estim_forest) 
  return(result_list)
}




#These are the subfunctions for the simulation process


# lambda^2 = sqrt(G)/2. 
# The relationship between ? and r�the dependence parameter of the H�sler�Reiss (HR) model�
# in the R package `evd` is discussed in the documentation of the `rmev` function.
# Express r in terms of G using the stdf expression 
# provided in Section 4.2.2 of https://link.springer.com/article/10.1007/s10687-024-00501-4
# and the details given on page 14 of http://cran.fhcrc.org/web/packages/evd/evd.pdf.

generate_forest <- function(
                            d ,
                            max_comp_size = 5) {
  
  
  # Random partition of vertices
  vertices <- 1:d
  perm <- sample(vertices)
  
  sizes <- c()
  
  remaining <- d
  
  while (remaining > 0) {
    
    s <- sample(
      1:min(max_comp_size, remaining),
      size = 1
    )
    
    sizes <- c(sizes, s)
    remaining <- remaining - s
  }
  
  blocks <- split(
    perm,
    rep(seq_along(sizes), sizes)
  )
  
  edge_list <- matrix(numeric(0), ncol = 2)
  
  for (block in blocks) {
    
    k <- length(block)
    
    if (k > 1) {
      
      # Random tree on k vertices
      tr <- sample_tree(k)
      
      ed <- ends(tr, E(tr))
      
      ed_global <- cbind(
        block[as.numeric(ed[, 1])],
        block[as.numeric(ed[, 2])]
      )
      
      edge_list <- rbind(edge_list, ed_global)
    }
  }
  
  # Create graph
  g <- graph.empty(n = d, directed = FALSE)
  
  if (nrow(edge_list) > 0) {
    g <- add_edges(g, t(edge_list))
  }
  
  V(g)$name <- as.character(1:d)
  V(g)$label <- V(g)$name
  list = list("forest" = g , "sizes" = sizes)
  return(list)
}



simulate_edge_coeffs <- function(sizes){
  

  
  sizes_non_singleton <- sizes[sizes > 1]
  
  ## one a per edge
  vec_a <- lapply(sizes_non_singleton, function(s){
    
    n_edges <- s - 1
    
    sapply(seq_len(n_edges), function(i){
      
      if(runif(1) < 0.5){
        1
      } else {
        runif(1, min = 0.2, max = 0.8)
      }
      
    })
    
  })
  
  ## one Gamma per edge
  vec_Gamma <- lapply(
    sizes_non_singleton,
    function(s) runif(s - 1, min = 0.2, max = 1)
  )
  
  list(
    vec_a = vec_a,
    vec_Gamma = vec_Gamma
  )
}


Noise_simulator <- function( N , d , shape) {
  bool = FALSE 
  #while(bool == FALSE) {
  #  df = (d^2 - d)/2
  #  Theta = runif(df , 0 , 0)
  #  R = p2P(Theta)
  #  if(is.positive.definite(R)) {
  #    bool = TRUE
  #  }
  #} 
  #Theta = P2p(R)
  myCop <- normalCopula(param = rep(0, choose(d,2)),
                      dim = d,
                      dispstr = "un") ### This is for indepndent margins
  #print(Theta)
  #myCop <- normalCopula(param = Theta, dim = d, dispstr = "un")
  myMvd <- mvdc(
    copula = myCop,
    margins = rep("unif", d),
    paramMargins = replicate(d, list(min = 0, max = 1), simplify = FALSE)
  )   
  U <- rMvdc(N, myMvd)
  frechet_quantile <- function(u) {
    (-log(u))^(-1 / shape)
  }
  
  X <- apply(U , c(1 , 2) , frechet_quantile)
  return(X) 
}




N_generate_Mix_hr <- function(N, A, sigma) {
  r <- ncol(A)
  Z <- vector('list', length = r)
  for(k  in 1:r){
    Z[[k]] <- matrix(0,nrow(A),N)
    sig <- which(A[,k]>0)
    lsig <- length(sig)
    if(lsig == 1){ Z[[k]][sig , ] <- -1/ log( runif(N , 0 , 1) ) * A[sig,k]  } 
    if (lsig >1)
    {
      sub_sigma <- sigma[sig , sig]
      Z[[k]][sig,] <- t(rmev(N, lsig, sigma = sub_sigma, model = "hr"))*A[sig,k] 
    }
  }
  M <- apply(simplify2array(Z),c(1,2),max)
  return(t(M))
}


get_trees <- function(graph) {
  comp <- components(graph)  # Get connected components
  trees <- lapply(unique(comp$membership), function(i) {
    induced_subgraph(graph, which(comp$membership == i))
  })
  return(trees)
}


get_all_connected_subgraphs <- function(graph) {
  # Total number of nodes
  nodes <- as.vector(V(graph))
  num_nodes <- length(nodes)
  
  # A list to store the vertex sets of the connected subgraphs
  all_subgraph_vertex_sets <- list()
  
  # Recursive backtracking helper function
  backtrack <- function(current_nodes, available_neighbors, forbidden_nodes) {
    # Save the current valid connected vertex set
    all_subgraph_vertex_sets[[length(all_subgraph_vertex_sets) + 1]] <<- current_nodes
    
    # Process neighbors that can be added to expand the subgraph
    for (u in available_neighbors) {
      # To prevent duplicate subgraphs, we do not revisit forbidden nodes
      if (u %in% forbidden_nodes) next
      
      # Find neighbors of node 'u' in the main graph
      u_neighbors <- as.vector(neighbors(graph, u))
      
      # New neighbors must not be in current_nodes or forbidden_nodes
      new_neighbors <- setdiff(u_neighbors, c(current_nodes, forbidden_nodes))
      
      # Combine current available neighbors with the new ones, excluding 'u' itself
      next_available <- unique(c(setdiff(available_neighbors, u), new_neighbors))
      
      # Recurse by adding 'u' to the current subgraph
      backtrack(c(current_nodes, u), next_available, forbidden_nodes)
      
      # After exploring all subgraphs including 'u', forbid 'u' for future branches
      forbidden_nodes <- c(forbidden_nodes, u)
    }
  }
  
  # Initialize the process starting from each node to ensure full coverage without duplicates
  forbidden <- c()
  for (i in 1:num_nodes) {
    start_node <- nodes[i]
    # Initial available neighbors are just the neighbors of the starting node
    init_neighbors <- as.vector(neighbors(graph, start_node))
    # Exclude any nodes that have already been completely exhausted in previous loops
    init_neighbors <- setdiff(init_neighbors, forbidden)
    
    backtrack(c(start_node), init_neighbors, forbidden)
    
    # Mark the start_node as forbidden for all subsequent iterations
    forbidden <- c(forbidden, start_node)
  }
  
  # Optional: Convert the collected vertex lists back into igraph objects
  actual_subgraphs <- lapply(all_subgraph_vertex_sets, function(v_set) {
    induced_subgraph(graph, vids = v_set)
  })
  
  return(actual_subgraphs)
}



coeff_construction <- function(edges, a , subtree){
  coeff <-1
  sub_edges <- as.data.frame(get.edgelist(subtree))  #
  V <- as.numeric(as_ids(V(subtree)))
  for (k in 1:nrow(edges)) {
    i <- edges[k, 1]
    j <- edges[k, 2]
    if(i %in% V | j %in% V ){
      row_match <- apply(sub_edges, 1, function(row) all(row == edges[k,]))
      if( any(row_match) ){
        coeff <- coeff * a[[paste0("a_", i, "_", j)]]
      }
      else{
        coeff <- coeff * (1-a[[paste0("a_", i, "_", j)]])
      }
    }
  }
  return(coeff)
}

###s

coeff_matrix_construction <- function( tree , vec_a , only_extr_dir = FALSE , conn_graph = NULL){
  ltree <- length(tree)
  edges <- as.data.frame(get.edgelist(tree))  #
  first_node <- as.numeric(edges[1,1])
  a <- list() 
  for (k in 1:nrow(edges)) {
    i <- edges[k, 1]
    j <- edges[k, 2]
    a[[paste0("a_", i, "_", j)]] <- vec_a[k]    # Assign a random value
  }
  if (is.null(conn_graph)){
       sub_conn_graphs <- get_all_connected_subgraphs(tree)
  }
  else{ sub_conn_graphs <- conn_graph  }
  coeff <- lapply( sub_conn_graphs, function(subtree) coeff_construction(edges , a , subtree)  )
  non_zero <- which(coeff != 0 )
  extr_dir <- sub_conn_graphs[non_zero]
  coeff <- coeff[non_zero]
  num_extr_dir <- length(extr_dir)
  A <- matrix(0 , nrow = ltree , ncol = num_extr_dir , byrow = TRUE)
  name_to_row <- setNames(seq_len(vcount(tree)), V(tree)$name)
  
  for (k in 1:num_extr_dir) {
    
    vertices_k <- V(extr_dir[[k]])$name
    
    extr_dir_index <- name_to_row[vertices_k]
    
    A[extr_dir_index, k] <- coeff[[k]]
  }
  
  
  list_extr_dir <- list()
  for(k in 1:length(extr_dir)){
    list_extr_dir[[length(list_extr_dir) + 1]] <- as.numeric(V(extr_dir[[k]])$name)
  }
  res <- list("coeff_matrix" = A ,"extreme_directions" = list_extr_dir  )
  return(res)
}


N_generate_mix_HR_tree <- function(N , tree , vec_a , vec_Gamma){
  A <- coeff_matrix_construction(tree , vec_a)$'coeff_matrix'
  Gamma <- complete_Gamma(vec_Gamma, tree)
  lambda_sq <- Gamma/4 
  X <- N_generate_Mix_hr(N , A , lambda_sq)
  return(X)
}


N_generate_mix_HR_forest <- function(N , trees , vec_a , vec_Gamma , d){
  #vec_a and vec_Gamma should be lists, each containing m vectors, where m represents the number of connected components of the forest�graph that are not isolated singletons.
  #Each element of these lists corresponds to a vector representing the coordinates of aa and GG for an edge. See example in test_function
  num_non_isol_comp <- 0
  X <- matrix(0 , nrow = N , ncol = d)
  for(k in 1:length(trees)){
    if(length(trees[[k]]) ==1 ) { 
      margin_k <- as.numeric(V(trees[[k]])$name)
      X[,margin_k] <-  -1/ log( runif(N , 0 , 1) ) }
    else{
      num_non_isol_comp <-  num_non_isol_comp + 1  
      margin_k <- as.numeric(V(trees[[k]])$name)
      X[,margin_k] <- N_generate_mix_HR_tree( N , trees[[k]] , vec_a[[num_non_isol_comp ]] , vec_Gamma[[num_non_isol_comp ]]) 
    }
  }
  return(X)
}



############These are the fucntions I have added for assesing exchange rate data 

get_all_connected_vertex_sets <- function(graph) {
  nodes <- seq_len(igraph::vcount(graph)); vertex_sets <- list()

  backtrack <- function(current, available, forbidden) {
    vertex_sets[[length(vertex_sets) + 1L]] <<- current
    for (u in available) {
      if (u %in% forbidden) next
      new_neighbors <- setdiff(as.integer(igraph::neighbors(graph, u)), c(current, forbidden))
      backtrack(c(current, u), unique(c(setdiff(available, u), new_neighbors)), forbidden)
      forbidden <- c(forbidden, u)
    }
  }

  forbidden <- integer(0)
  for (node in nodes) {
    backtrack(node, setdiff(as.integer(igraph::neighbors(graph, node)), forbidden), forbidden)
    forbidden <- c(forbidden, node)
  }

  vertex_sets
}

coeff_matrix_construction_fast <- function(tree, vec_a, conn_sets = NULL, tol = 1e-12) {
  d <- igraph::vcount(tree)
  edges <- igraph::as_edgelist(tree, names = FALSE)
  if (length(vec_a) != nrow(edges)) stop("vec_a must contain one value per edge.")

  vec_a[abs(vec_a) < tol] <- 0
  vec_a[abs(vec_a - 1) < tol] <- 1

  if (is.null(conn_sets)) conn_sets <- get_all_connected_vertex_sets(tree)

  coeff <- vapply(conn_sets, function(J) {
    inside <- logical(d); inside[J] <- TRUE
    left <- inside[edges[, 1]]; right <- inside[edges[, 2]]
    internal <- left & right
    boundary <- xor(left, right)

    if (any(vec_a[internal] == 0) || any(vec_a[boundary] == 1)) return(0)
    prod(vec_a[internal]) * prod(1 - vec_a[boundary])
  }, numeric(1))

  keep <- which(abs(coeff) > tol)
  extreme_directions <- conn_sets[keep]
  coeff <- coeff[keep]

  A <- matrix(0, nrow = d, ncol = length(keep))
  for (k in seq_along(extreme_directions)) A[extreme_directions[[k]], k] <- coeff[k]

  vertex_names <- igraph::V(tree)$name
  if (!is.null(vertex_names)) extreme_directions <- lapply(extreme_directions, function(J) as.numeric(vertex_names[J]))

  list(coeff_matrix = A, extreme_directions = extreme_directions)
}

extract_result_fast <- function(estimation_fitted, connected_sets = NULL) {
  estim_forest <- estimation_fitted$`estimated forest`
  pairs_A <- estimation_fitted$`estimated parameters`[, 1]
  pairs_Gamma <- estimation_fitted$`estimated parameters`[, 2]

  igraph::V(estim_forest)$name <- as.character(seq_len(igraph::vcount(estim_forest)))
  obj <- coeff_matrix_construction_fast(estim_forest, pairs_A, conn_sets = connected_sets)

  list(A = obj$coeff_matrix, Gamma = complete_Gamma(pairs_Gamma, estim_forest), extreme_directions = obj$extreme_directions)
}


##This function computes the empirical extremal correlation between two coordinates
empirical_chi_matrix <- function(data, q) {
  data <- as.matrix(data); data <- data[complete.cases(data), , drop = FALSE]
  n <- nrow(data); d <- ncol(data)
  thresholds <- apply(data, 2, quantile, probs = q, names = FALSE)
  exceedances <- sweep(data, 2, thresholds, ">")
  chi_emp <- crossprod(exceedances) / (n * (1 - q))
  diag(chi_emp) <- 1
  chi_emp
}

####This function computes the the sum of squared differences between the fitted and empirical_chi
prepare_mixHR <- function(A, tol = 1e-12) {
  list(A = A, supports = lapply(seq_len(nrow(A)), function(i) which(A[i, ] > tol)))
}

stdf_HR_vec <- function(x1, x2, Gamma) {
  x1 * stats::pnorm(log(x1 / x2) + Gamma / 2, sd = sqrt(Gamma)) + x2 * stats::pnorm(log(x2 / x1) + Gamma / 2, sd = sqrt(Gamma))
}

pairwise_chi_loss_fast <- function(A, Gamma, chi_emp, tol = 1e-12) {
  d <- nrow(A); mix <- prepare_mixHR(A, tol); chi_fit <- diag(1, d)

  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      common <- intersect(mix$supports[[i]], mix$supports[[j]])

      if (length(common)) {
        ai <- A[i, common]
        aj <- A[j, common]
        chi_fit[i, j] <- chi_fit[j, i] <- sum(ai + aj - stdf_HR_vec(ai, aj, Gamma[i, j]))
      } else {
        chi_fit[i, j] <- chi_fit[j, i] <- 0
      }
    }
  }

  differences <- chi_emp[upper.tri(chi_emp)] - chi_fit[upper.tri(chi_fit)]
  list(loss = sum(differences^2), chi_fit = chi_fit, differences = differences)
}





fit_mixHR_chi_loss <- function(data, Grid_points_A, initial, q_values, pen, n_workers = 5, MST, connected_sets) {
  data <- as.matrix(data); N <- nrow(data)
  cl <- parallel::makeCluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  functions <- c("main", "stdf_HR", "stdf_mix_HR", "stdf_HR_r", "stdfEmp", "loss_function", "minimization", "estim_within_edge", "param_estim", "cross_validation")
  parallel::clusterExport(cl, functions, envir = .GlobalEnv)

  summary <- data.frame(q = q_values, tail_probability = 1 - q_values, k = NA_integer_, loss = NA_real_)

  for (s in seq_along(q_values)) {
    q <- q_values[s]; k <- round(N * (1 - q))
    lambda_star <- 1 / sqrt(k)
    lambda_grid <- lambda_star * 10^seq(-5, 3, length.out = 40)

    estimation <- main(data = data, grid = Grid_points_A, lambda_grid = lambda_grid, k = k, start = initial, pen_exp = pen, cl = cl, estim_tree = MST)
    params <- extract_result_fast(estimation, connected_sets)
    chi_emp <- empirical_chi_matrix(data, q)
    loss_result <- pairwise_chi_loss_fast(params$A, params$Gamma, chi_emp)

    summary$k[s] <- k
    summary$loss[s] <- loss_result$loss

    cat("q =", q, "| k =", k, "| loss =", loss_result$loss, "\n")

    rm(estimation, params, chi_emp, loss_result)
    gc()
  }

  summary
}





