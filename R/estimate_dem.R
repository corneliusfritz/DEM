#' Simulate events based on specified formulas and coefficients
#'
#' @param events A matrix representing the events.
#' @param formula_0_1 A formula for the 0 to 1 transition.
#' @param formula_1_0 A formula for the 1 to 0 transition.
#' @param coef_0_1 Coefficients for the 0 to 1 transition.
#' @param coef_1_0 Coefficients for the 1 to 0 transition.
#' @param coef_0_1_popularity Popularity coefficient for the 0 to 1 transition.
#' @param coef_1_0_popularity Popularity coefficient for the 1 to 0 transition.
#' @param n_events Number of events to simulate.
#' @param time Time duration for the simulation.
#' @param max_events Maximum number of events.
#' @param n_nodes Number of nodes.
#' @param verbose Logical indicating whether to print verbose output.
#' @param time_changepoints Time changepoints for the simulation.
#' @param baseline_0_1 Baseline for the 0 to 1 transition.
#' @param baseline_1_0 Baseline for the 1 to 0 transition.
#' @importFrom stats poisson glm formula model.matrix update
#' @importFrom data.table setDT
#' @importFrom survival coxph Surv
#' @importFrom Rcpp evalCpp
#' @param simultaneous_interactions Logical indicating whether simultaneous interactions are allowed.
#' @return A matrix of simulated events.
#' @export
dem.simulate = function(events = matrix(0, 0, 4),
                        formula_0_1,
                        formula_1_0,
                        coef_0_1,
                        coef_1_0,
                        coef_0_1_popularity = 0,
                        coef_1_0_popularity = 0,
                        n_events = 0,
                        time = 0,
                        max_events = 40000,
                        n_nodes,
                        verbose = FALSE,
                        time_changepoints = NULL,
                        baseline_0_1 = NULL,
                        baseline_1_0 = NULL,
                        simultaneous_interactions = FALSE,
                        seed = 123) {
  set.seed(seed)

  if (!is.null(time_changepoints) &
      length(coef_1_0_popularity) != 1) {
    formula_0_1 <- update(formula_0_1,  ~ intercept + .)
    formula_1_0 <- update(formula_1_0,  ~ intercept + .)
    coef_0_1 <- c(0, coef_0_1)
    coef_1_0 <- c(0, coef_1_0)
  } else {
    if (!is.null(time_changepoints)) {
      message(
        paste(
          "You are using time-varying coefficients without popularity coefficients.",
          "We assume that the first element of the terms is the intercept term"
        )
      )
    }
  }

  preprocessed = formula_preprocess(
    formula_1_0 = formula_1_0,
    formula_0_1 = formula_0_1,
    events = events,
    n_nodes = n_nodes
  )
  if ((n_events == 0) & (n_events == time)) {
    stop("You need to specify either 'n_events' or 'time'.")
  }
  if ((n_events > 0) & (time > 0)) {
    stop("You need to specify either 'n_events' or 'time', not both.")
  }
  coef_1_0_augmented = numeric(length = length(preprocessed$transformation_list))
  coef_1_0_augmented[match(preprocessed$preprocess_1_0$coef_names,
                           preprocessed$coef_names)] = coef_1_0


  coef_0_1_augmented = numeric(length = length(preprocessed$transformation_list))
  coef_0_1_augmented[match(preprocessed$preprocess_0_1$coef_names,
                           preprocessed$coef_names)] = coef_0_1

  if (!is.null(time_changepoints)) {
    res <- simulate_from_empty_timevarying(
      n_nodes = preprocessed$n_nodes,
      coef_0_1 = coef_0_1_augmented,
      coef_1_0 = coef_1_0_augmented,
      pop_coef_0_1 =  coef_0_1_popularity,
      pop_coef_1_0 = coef_1_0_popularity,
      baseline_0_1 = baseline_0_1,
      max_events = max_events,
      time_changepoints = time_changepoints,
      baseline_1_0 = baseline_1_0,
      transformations = preprocessed$transformation_list,
      terms = preprocessed$term_names,
      verbose = verbose,
      directed = F,
      data_list = preprocessed$data_list,
      simultaneous_interactions = simultaneous_interactions,
      seed = seed
    )
    data_tmp <- res[length(res)]
    res <- res[-length(res)]
    time_changepoints <- c(0, time_changepoints)
    for (i in 1:length(res)) {
      res[[i]][, 1] <- res[[i]][, 1] + time_changepoints[i]
    }
    # Check which time slices have information and exlcude the slices with no observations
    exclude <- unlist(lapply(res, FUN = function(x) x[2] ==0))
    res <- res[!exclude]
    res <- do.call(rbind, res)
    # return(list(res, data_tmp))
    # return(res)
  } else {
    return(
      simulate_from_empty(
        n_nodes = preprocessed$n_nodes,
        coef_0_1 = coef_0_1_augmented,
        coef_1_0 = coef_1_0_augmented,
        pop_coef_0_1 =  coef_0_1_popularity,
        pop_coef_1_0 = coef_1_0_popularity,
        n_events = n_events,
        time = time,
        max_events = max_events,
        transformations = preprocessed$transformation_list,
        terms = preprocessed$term_names,
        verbose = verbose,
        directed = F,
        data_list = preprocessed$data_list,
        simultaneous_interactions = simultaneous_interactions,
        seed = seed
      )
    )
  }
}

#' @export
get_ranking = function(object,
                       verbose = FALSE,
                       k_max = 1000,
                       edgelist_test) {
  formula_0_1 <- object$formula_0_1
  formula_1_0 <- object$formula_1_0
  n_nodes <- object$n_nodes
  if(class(object$model_0_1) == "dem.mm"){
    coef_0_1 <- object$model_0_1$est_nonpop
    coef_1_0 <- object$model_1_0$est_nonpop
    coef_0_1_popularity <-  object$model_0_1$est_pop
    coef_1_0_popularity <- object$model_1_0$est_pop
  } else {
    coef_0_1 <- object$model_0_1$coef
    coef_1_0 <- object$model_1_0$coef
    coef_0_1_popularity <- rep(0, n_nodes)
    coef_1_0_popularity <- rep(0, n_nodes)
  }
  simultaneous_interactions = object$simultaneous_interactions

  preprocessed = formula_preprocess(
    formula_1_0 = formula_1_0,
    formula_0_1 = formula_0_1,
    events = object$events,
    n_nodes = n_nodes
  )
  coef_1_0_augmented = numeric(length = length(preprocessed$transformation_list))
  coef_1_0_augmented[match(preprocessed$preprocess_1_0$coef_names,
                           preprocessed$coef_names)] = coef_1_0


  coef_0_1_augmented = numeric(length = length(preprocessed$transformation_list))
  coef_0_1_augmented[match(preprocessed$preprocess_0_1$coef_names,
                           preprocessed$coef_names)] = coef_0_1
  # browser()
  tmp <- get_probabilities_per_test_event(
    n_nodes = preprocessed$n_nodes,
    coef_0_1 = coef_0_1_augmented,
    coef_1_0 = coef_1_0_augmented,
    pop_coef_0_1 =  coef_0_1_popularity,
    pop_coef_1_0 = coef_1_0_popularity,
    transformations = preprocessed$transformation_list,
    terms = preprocessed$term_names,
    verbose = verbose,
    directed = F,
    edgelist_test = edgelist_test,
    edgelist_train = object$events,
    data_list = preprocessed$data_list,
    simultaneous_interactions = simultaneous_interactions,
    k = k_max
  )
  # plot(tmp[[1]]$predicted[,3])
  # x <- tmp[[9]]
  info <- unlist(lapply(tmp, function(x){
    keys_observed = paste(x$observed[,1], x$observed[,2], sep = "_")
    keys_predicted = paste(x$predicted[,1], x$predicted[,2], sep = "_")
    # keys_observed%in% keys_predicted
    # Where are both observations matched?
    return(match(keys_observed, keys_predicted) - 1 + nrow(x$observed))
  }))
  info[is.na(info)] <- k_max+1
  # tmp[[2]]
  #
  # which(info ==1)
  # edgelist_test[which(info ==1),]

  return(data.frame(Cutpoint = 0:k_max, Recall = c(0,findInterval(x = 1:k_max, sort(info))/length(sort(info)))))
}

#' @export
do_call = function(list_adj) {
  # res = do.call(rbind, list_adj)
  # cat(dim(res))
  return(do.call(rbind, list_adj))
}

#' @export
do_call_full_old = function(list_adj, max_time) {
  res = do.call(rbind, list_adj)
  rm(list_adj)
  gc()
  res <- data.frame(res)
  setDT(list_adj)
  res <-  data.table(res)
  names(res)[1:6] = c("time", "from_to", "status", "event", "from", "to")
  res <-  res[order(from_to)]
  tmp <- res[, .(time_end =  c(time[-1], max_time),
                 event = c(event[-1], 0)), by = from_to]
  res = cbind(time_end = tmp$time_end, res)
  res$event  = tmp$event
  res = res[time != time_end]
  return(as.matrix(res))
}

#' @export
do_call_full = function(res, max_time) {
  res = do.call(rbind, res)
  # res <- rbindlist(list_adj)
  gc()
  res <- data.frame(res)
  setDT(res)

  setnames(
    res,
    old = names(res)[1:6],
    new = c("time", "from_to", "status", "event", "from", "to")
  )
  setorder(res, from_to)

  tmp <- res[, .(time_end = c(time[-1], max_time),
                 event = c(event[-1], 0)), by = from_to]
  res[, `:=`(time_end = tmp$time_end, event = tmp$event)]
  rm(tmp)
  gc(full = TRUE)
  rows_to_remove <- which(res$time == res$time_end)
  setcolorder(res, c("time_end", setdiff(names(res), "time_end")))

  res <- data.frame(res)
  res <- res[-rows_to_remove, ]
  gc(full = TRUE)
  return(as.matrix(res))
}
#
#
# formula_preprocess_single_alt = function(formula =  ~ current_interaction + current_common_partners){
#   tmp_transformation_vec = c()
#   relating_vec = c()
#   tmp_transformation_names = c()
#   tmp_transformation_vec_only_data = c()
#   tmp_transformation_names_only_data = c()
#
#
#   data_per_term = list()
#   transformation_list = list()
#   coef_names = list()
#   term_names = list()
#   terms = attr(terms.formula(formula),"term.labels")
#   match_special = grep(pattern = "\\(",x = terms)
#   match_normal = (1:length(terms))[!1:length(terms) %in% match_special]
#   data_per_term[match_normal] =  matrix(data = 0)
#     replicate(length(indicator_normal), matrix(data = 0), simplify=FALSE)
#   match_special
#
#   for(i in 1:length(match_special)){
#     # tmp = terms[match_special[i]]
#     tmp = "cov_symm(data = continuous_cov, transformation = 2)"
#     info = gsub("[\\(\\)]", "", regmatches(tmp, gregexpr("\\(.*?\\)", tmp))[[1]])
#
#   }
#
#   return(list(data_list = data_per_term[order(relating_vec)],
#               transformation_list = transformation_per_term[order(relating_vec)],
#               coef_names = coef_name_per_term[order(relating_vec)],
#               term_names = name_per_term[order(relating_vec)]))
# }

#' Preprocess Formula for Model Terms
#'
#' This function parses a model formula and processes transformation and data terms within it.
#' It supports identifying terms with transformations and data specifications, as well as
#' handling terms that are purely data or purely transformation-based. The function outputs
#' structured lists for each term’s data, transformation, and coefficient names.
#'
#' @param formula An R formula object that specifies the model terms, with the form
#'        `~ term1 + term2 + ...`. Transformation terms can be indicated with `transformation = ...`,
#'        and data terms with `data = ...`.
#'
#' @return A list with the following components:
#' \item{data_list}{A list of matrices corresponding to each term in the formula, ordered by
#' the original formula specification. Each matrix contains data for terms with `data = ...`,
#' and empty matrices for terms without specified data.}
#' \item{transformation_list}{A character vector indicating the transformation type for each
#' term, ordered as in `data_list`. Terms without transformations are labeled `"identity"`.}
#' \item{coef_names}{A character vector of coefficient names derived from each term's
#' transformation and data specifications, ordered as in `data_list`.}
#' \item{term_names}{A character vector of the original term names as specified in the formula,
#' ordered as in `data_list`.}
#'
#' @details
#' The function separates terms with `transformation = ...` and `data = ...` specifications
#' and handles them differently based on whether they include a data argument only, a
#' transformation argument only, or both. Terms without explicit transformations or data are
#' treated as "normal" terms, retaining their original formula notation.
#'
#' @examples
#' formula_preprocess_single(~ current_interaction + current_common_partners)
#' formula_preprocess_single(~ term1 + transformation = log(data = data1))
#'
#' @keywords internal
#' @export
formula_preprocess_single = function(formula =  ~ current_interaction + current_common_partners) {
  tmp_transformation_vec = c()
  relating_vec = c()
  tmp_transformation_names = c()
  tmp_transformation_vec_only_data = c()
  tmp_term_names_only_data = c()

  if (length(attr(terms.formula(formula), "term.labels")) == 0) {
    formula <- update(formula,  ~ intercept + .)
  }

  terms = attr(terms.formula(formula), "term.labels")
  # Where special terms including data or transformation arguments used?
  indicator_transformation = grep(pattern = "transformation =", x = terms)
  indicator_data = grep(pattern = "data =", x = terms)
  indicator_only_data = indicator_data[which(!indicator_data %in% indicator_transformation)]
  indicator_normal = which(!(1:length(terms)) %in% c(indicator_transformation, indicator_data))
  data_list_of_transformation_terms = list()
  data_list_of_only_data_terms = list()
  n = 1
  if (length(indicator_transformation) > 0) {
    terms_with_transformation = terms[indicator_transformation]
    for (i in 1:length(terms_with_transformation)) {
      name_term = sub("transformation.*", "", terms_with_transformation[i])
      name_term = gsub(pattern = "\\(",
                       replacement = "",
                       x = name_term)
      tmp_term = stringr::str_split(terms_with_transformation[i], " ")[[1]]
      # Where is transformation in cut_term?
      cut_term = tmp_term[grep(pattern = "transformation", tmp_term) + 2]
      # Does the term also include data?
      data_term = tmp_term[grep(pattern = "data", tmp_term) + 2]
      data_term = gsub(pattern = ",",
                       replacement = " ",
                       x = data_term)
      data_term = trimws(gsub(
        pattern = ")",
        replacement = " ",
        x = data_term
      ))
      # cut_term = sub(".*type =", "", terms_with_transformation[i])
      cut_term = gsub('[^[:alnum:] ]', '', cut_term)
      if (length(data_term) > 0) {
        names(cut_term) = paste(name_term, data_term, cut_term, sep = "_")
      } else {
        names(cut_term) = paste(name_term, cut_term, sep = "_")
      }

      tmp_transformation_vec = c(tmp_transformation_vec, cut_term)
      tmp_transformation_names = c(tmp_transformation_names, name_term)

      relating_vec = c(relating_vec, match(terms_with_transformation[i], terms))
      if (length(data_term) > 0) {
        for (j in 1:length(tmp_type)) {
          data_list_of_transformation_terms[[n]] =  eval(parse(text = data_term), environment(formula))
          n = n + 1
        }
      } else {
        data_list_of_transformation_terms = c(data_list_of_transformation_terms,
                                              replicate(1, matrix(data = 0), simplify = FALSE))
        n = n + 1
      }
    }
  }

  n = 1
  tmp = "identity"
  if (length(indicator_only_data) > 0) {
    terms_only_data = terms[indicator_only_data]
    for (i in 1:length(terms_only_data)) {
      name_term = sub("data.*", "", terms_only_data[i])
      name_term = gsub(pattern = "\\(",
                       replacement = "",
                       x = name_term)
      tmp_term = stringr::str_split(terms_only_data[i], " ")[[1]]
      data_term = tmp_term[grep(pattern = "data", tmp_term) + 2]
      data_term = trimws(gsub(
        pattern = ")",
        replacement = " ",
        x = data_term
      ))
      # Add data
      data_list_of_only_data_terms[[n]] =  eval(parse(text = data_term), environment(formula))
      names(tmp) = paste(name_term, data_term, sep = "_")
      tmp_transformation_vec_only_data = c(tmp_transformation_vec_only_data, tmp)
      tmp_term_names_only_data = c(tmp_term_names_only_data, name_term)
      relating_vec = c(relating_vec, match(terms_only_data[i], terms))

      n = n + 1
    }
  }

  data_per_term = c(
    data_list_of_transformation_terms,
    data_list_of_only_data_terms,
    replicate(length(indicator_normal), matrix(data = 0), simplify = FALSE)
  )
  transformation_per_term = c(
    tmp_transformation_vec,
    tmp_transformation_vec_only_data,
    rep("identity", times = length(indicator_normal))
  )
  coef_name_per_term = c(names(tmp_transformation_vec),
                         names(tmp_transformation_vec_only_data),
                         terms[indicator_normal])
  coef_name_per_term = sub(pattern = "\\[\\[",
                           replacement = "_",
                           x = coef_name_per_term)
  coef_name_per_term = sub(pattern = "\\]\\]",
                           replacement = "",
                           x = coef_name_per_term)
  name_per_term = c(tmp_transformation_names, tmp_term_names_only_data, terms[indicator_normal])
  # relating_vec = c(relating_vec, terms[indicator_normal])
  relating_vec = c(relating_vec, match(terms[indicator_normal], terms))
  coef_name_per_term = gsub(pattern = "__",
                            replacement = "_",
                            x = coef_name_per_term)

  return(
    list(
      data_list = data_per_term[order(relating_vec)],
      transformation_list = transformation_per_term[order(relating_vec)],
      coef_names = coef_name_per_term[order(relating_vec)],
      term_names = name_per_term[order(relating_vec)]
    )
  )
}

#' Preprocess Formulas for Model Terms with Event and Node Information
#'
#' This function processes two model formulas, each of which can specify transformation
#' and data arguments, and combines the preprocessed results with additional event and node information.
#' It identifies unique coefficient names across both formulas, determining which terms to include
#' based on uniqueness, and returns structured lists for data, transformations, and term names.
#'
#' @param formula_1_0 An R formula specifying model terms, with the form `~ term1 + term2 + ...`,
#'        including optional `transformation = ...` and `data = ...` arguments. Typically, this formula
#'        represents the model's `1 -> 0` terms.
#' @param formula_0_1 An R formula for the `0 -> 1` model terms, also specifying terms with
#'        optional `transformation = ...` and `data = ...` arguments.
#' @param events A data frame or list representing the events associated with the model,
#'        for use in estimating or evaluating the model.
#' @param n_nodes An integer specifying the number of nodes in the network or model structure.
#' @param exo_breaks Optional; a vector or list specifying external breaks, if applicable,
#'        for segmenting the data across the terms.
#'
#' @return A list containing the following components:
#' \item{events}{The events input, retained for use in model estimation or evaluation.}
#' \item{n_nodes}{The number of nodes specified in the input.}
#' \item{data_list}{A combined list of matrices for each term’s data, from both formulas,
#' where each matrix corresponds to the data for a specific term.}
#' \item{transformation_list}{A combined character vector of transformation types for
#' each term, with `"identity"` for terms without specified transformations.}
#' \item{coef_names}{A character vector of coefficient names for each term, combining terms
#' across both formulas and ensuring uniqueness.}
#' \item{term_names}{A character vector of term names, ordered to match `data_list`.}
#' \item{preprocess_1_0}{The output list from `formula_preprocess_single` applied to `formula_1_0`.}
#' \item{preprocess_0_1}{The output list from `formula_preprocess_single` applied to `formula_0_1`.}
#' \item{included_1_0}{A logical vector indicating whether each term in `coef_names`
#' comes from `formula_1_0`.}
#' \item{included_0_1}{A logical vector indicating whether each term in `coef_names`
#' comes from `formula_0_1`.}
#'
#' @details
#' The function first calls `formula_preprocess_single` on `formula_1_0` and `formula_0_1`
#' separately to obtain individual term processing details. It then identifies unique terms
#' across both formulas and combines the term data, transformations, and coefficient names
#' into a single output list, structured for use in further modeling or evaluation.
#'
#' @examples
#' formula_preprocess(
#'   formula_1_0 = ~ current_interaction + current_common_partners,
#'   formula_0_1 = ~ general_common_partners,
#'   events = event_data,
#'   n_nodes = 100
#' )
#'
#' @seealso \code{\link{formula_preprocess_single}}
formula_preprocess = function(formula_1_0 =  ~ current_interaction + current_common_partners,
                              formula_0_1 =  ~ general_common_partners,
                              events,
                              n_nodes,
                              exo_breaks = NULL,
                              fixed_effects = FALSE) {

  if(fixed_effects){
    formula_1_0 <- update(formula_1_0,  ~ . - intercept)
    formula_0_1 <- update(formula_0_1,  ~ . - intercept)
  }

  preprocess_1_0 = formula_preprocess_single(formula_1_0)
  preprocess_0_1 = formula_preprocess_single(formula_0_1)
  all_included = c(preprocess_1_0$coef_names, preprocess_0_1$coef_names)
  all_unique = unique(all_included)
  preprocess_1_0$include = preprocess_1_0$coef_names %in% all_unique
  all_unique = all_unique[!all_unique %in% preprocess_1_0$coef_names]
  preprocess_0_1$include = preprocess_0_1$coef_names %in% all_unique

  res = list(
    events = events,
    n_nodes = n_nodes,
    data_list = c(preprocess_1_0$data_list[preprocess_1_0$include], preprocess_0_1$data_list[preprocess_0_1$include]),
    transformation_list = c(
      preprocess_1_0$transformation_list[preprocess_1_0$include],
      preprocess_0_1$transformation_list[preprocess_0_1$include]
    ),
    coef_names = c(preprocess_1_0$coef_names[preprocess_1_0$include], preprocess_0_1$coef_names[preprocess_0_1$include]),
    term_names = c(preprocess_1_0$term_names[preprocess_1_0$include], preprocess_0_1$term_names[preprocess_0_1$include]),
    preprocess_1_0 = preprocess_1_0,
    preprocess_0_1 = preprocess_0_1
  )

  if (FALSE %in% unique(unlist(lapply(res$data_list, dim))) %in% c(1, n_nodes)) {
    stop("Some of the covariate data is of the wrong format! Please check.")
  }

  res$included_1_0 <- res$coef_names %in% preprocess_1_0$coef_names
  res$included_0_1 <- res$coef_names %in% preprocess_0_1$coef_names
  res$formula_0_1 <- formula_0_1
  res$formula_1_0 <- formula_1_0
  return(res)
}

get_start_coefs <- function(formula,
                            n_nodes,
                            fixed_effects,
                            time_changepoints) {
  # Make sure that if popularity estimates are needed, the intercept term is excluded
  if(fixed_effects){
    formula <- update(formula,  ~ . - intercept)
  }
  coef_nonpop <- rep(0, length(attr(terms(formula), "term.labels")))
  if (fixed_effects) {
    coef_pop <- rep(-5, n_nodes)
  } else {
    coef_pop <- rep(0, n_nodes)
  }
  coef_time <- rep(0, length(time_changepoints))
  return(list(
    coef_nonpop = coef_nonpop,
    coef_pop = coef_pop,
    coef_time = coef_time
  ))
}




#' Durational Event Model (DEM)
#'
#' This function estimates a dynamic model for network event data using specified formulas
#' and various control parameters. It can incorporate exogenous events, fixed effects,
#' and semi-parametric or parametric modeling approaches, with an option to use
#' Newton-Raphson estimation or Majorization-Minimization (MM) techniques.
#'
#' @param events A matrix of event data. Each row represents an event with columns for
#' event attributes, including event time, type, and node pair information.
#' @param training_start Numeric; the starting point in time for training data. If `0`,
#' all events are included.
#' @param formula_1_0 An R formula for `1 -> 0` model terms, specifying transformations
#' and data as needed.
#' @param formula_0_1 An R formula for `0 -> 1` model terms.
#' @param n_nodes Integer; the number of nodes in the network.
#' @param time_changepoints Optional; a vector specifying times of changepoints when the
#' baseline intensities can change.
#' @param labels_changepoints Optional; labels for changepoints, to define cyclical baselines you have to repeat labels for the particular changepoints.
#' @param newton_estimation Logical; if `TRUE`, use Newton-Raphson estimation instead of MM.
#' @param verbose Logical; if `TRUE`, print verbose output during processing.
#' @param weighting Logical; if `TRUE`, apply weights to the events during estimation.
#' @param simultaneous_interactions Logical; if `TRUE`, simultaneous interactions are allowed.
#' @param semiparametric Logical; if `TRUE`, use semi-parametric estimation.
#' @param subsample Numeric; proportion of data to subsample for faster estimation (default is 1).
#' @param fixed_effects Logical; if `TRUE`, include fixed effects for each node.
#' @param it_max Integer; maximum number of iterations for estimation algorithms.
#' @param tol Numeric; convergence tolerance for the estimation algorithm.
#' @param accelerated Logical; if `TRUE`, apply acceleration to the MM algorithm.
#' @param only_0_1 Logical; if `TRUE`, only estimate the `0 -> 1` model.
#' @param only_1_0 Logical; if `TRUE`, only estimate the `1 -> 0` model.
#' @param coef_0_1 Numeric vector stating where the estimation of the formation (0->1) model should start.
#' Depending on the model, you need to specify parameters for the sufficient
#' statistics (called non-popularity estimates), the popularity estimates,
#' and time estimates.
#' The order of the statistics should be exactly the same one: c(est_nonpop, est_pop, est_time).
#' If no coefficients are provided est_nonpop and est_time are initialized at zero,
#' while est_pop is set to -5 for all actors (due to the expected sparsity).
#' @param coef_1_0 Numeric vector stating where the estimation of the formation (1->0) model should start.
#' Depending on the model, you need to specify parameters for the sufficient
#' statistics (called non-popularity estimates), the popularity estimates,
#' and time estimates.
#' The order of the statistics should be exactly the same one: c(est_nonpop, est_pop, est_time).
#' If no coefficients are provided est_nonpop and est_time are initialized at zero,
#' while est_pop is set to -5 for all actors (due to the expected sparsity).
#' @param exogenous_end Numerical value indicating if there is an exogenous end to the observed events.
#' If no end point is provided, the estimation assumes that the time of the last event
#' marks the end of the observational period. Note that without loss of generality,
#' the beginning of the period is always assumed to be 0. If this is is not the case,
#' one has to shift all the observed event times so that the start is at 0.
#'
#' @return A list of class "dem" containing the following components:
#' \item{call}{The original function call.}
#' \item{event_numbers}{A vector containing the count of `0 -> 1` and `1 -> 0` events.}
#' \item{model_1_0}{The fitted model for `1 -> 0` events, or `NA` if not estimated.}
#' \item{model_0_1}{The fitted model for `0 -> 1` events, or `NA` if not estimated.}
#'
#' @details
#' This function handles complex network event data by preprocessing event and node information,
#' allowing for dynamic estimation of events between node pairs over time. It optionally
#' applies semi-parametric methods, Newton-Raphson updates, and fixed effects. Exogenous changes
#' can be incorporated as artificial events.
#'
#' @seealso \code{\link{formula_preprocess}}, \code{\link{formula_preprocess_single}}
#' @export
dem = function(events,
               training_start = 0,
               exogenous_end = NULL,
               formula_1_0,
               formula_0_1,
               n_nodes,
               time_changepoints = NULL,
               labels_changepoints = NULL,
               estimate = "Blockwise",
               verbose = F,
               weighting = T,
               simultaneous_interactions = T,
               semiparametric = F,
               subsample = 1,
               fixed_effects = F,
               it_max = 100,
               tol = 1e-10,
               accelerated = F,
               estimate_0_1 = TRUE,
               estimate_1_0 = TRUE,
               coef_0_1 = NULL,
               coef_1_0 = NULL,
               return_data = FALSE) {
  call <- sys.calls()[[1]]
  if (!is.matrix(events)) {
    stop("Events must be a matrix.")
  }
  number_0_1 <- sum(events[, 4] == 1)
  number_1_0 <- length(events[, 4]) - number_0_1
  event_numbers <- c(number_0_1, number_1_0)
  # If exogenous changes to the baseline intensity are provided, we add them as artificial events with type 3
  if (!is.null(time_changepoints)) {
    if (estimate == "NR") {
      events <- rbind(events, cbind(time_changepoints, 1, 2, 3))
    }
    # # Prepare the outcome
    # if(alt){
    #   events = rbind(events, cbind(time_changepoints, 1, 2, 3))
    # }
    if (!is.null(exogenous_end)) {
      events = rbind(events, cbind(exogenous_end, 1, 2, 3))
    }
    events = events[order(events[, 1]), ]

  }

  if (training_start != 0) {
    if (training_start >= max(events[, 1])) {
      stop("The proposed starting time is after the last event.")
    }
    # If we start not from the beginning all change points that are before
    # the training will be deleted
    # browser()
    if (!is.null(time_changepoints)) {
      labels_changepoints <- labels_changepoints[time_changepoints > training_start]
      time_changepoints <- time_changepoints[time_changepoints > training_start]
    }
    training_start <- min(which(unique(events[, 1]) > training_start)) -
      1

  }

  # If the baseline intensity is a constant and no fixed effects are needed,
  # the estimation can be done with glm
  if (!fixed_effects & is.null(time_changepoints) ) {
    estimate <- "NR"
  }
  if (is.null(labels_changepoints)) {
    labels_changepoints <- time_changepoints
  }
  if (!(estimate != "Blockwise") & weighting) {
    weighting <- FALSE
    message(
      paste(
        "Weighting is currently only supported for the current model when it is estimated with Newton Raphon Methods.\n",
        "Therefore, we have set the weighting parameter to FALSE."
      )
    )
  }

  preprocessed = formula_preprocess(
    formula_1_0 = formula_1_0,
    formula_0_1 = formula_0_1,
    events = events,
    n_nodes = n_nodes,
    fixed_effects = fixed_effects
  )
  preprocessed_tmp = preprocess(
    edgelist = as.matrix(preprocessed$events),
    n_nodes = n_nodes,
    terms = preprocessed$term_names,
    data_list = preprocessed$data_list,
    transformations = preprocessed$transformation_list,
    verbose = verbose,
    directed = F,
    build_time = training_start,
    simultaneous_interactions = simultaneous_interactions
  )


  colnames(preprocessed_tmp) = c(
    "time_new",
    "time",
    "pair_id",
    "status",
    "event",
    "from",
    "to",
    "from_avail",
    "to_avail",
    preprocessed$coef_names
  )
  preprocessed_tmp = data.frame(preprocessed_tmp)
  preprocessed_tmp$diff = preprocessed_tmp$time_new - preprocessed_tmp$time
  # cat(sum(preprocessed_tmp$diff<0))
  preprocessed_tmp$diff[preprocessed_tmp$diff <= 0] = NA
  preprocessed_tmp$offset = log(preprocessed_tmp$diff)
  preprocessed_tmp$event[is.infinite(preprocessed_tmp$offset)] = NA
  preprocessed_tmp$avail = (preprocessed_tmp$from_avail + preprocessed_tmp$to_avail) == 2
  #
  #     data_alt <- preprocessed_tmp[preprocessed_tmp$time_new ==max(preprocessed_tmp$time_new),]
  #     head(data_tmp[[1]])
  #     head(data_alt)


  # preprocessed_tmp

  matching = c("event", "offset", "status", preprocessed$coef_names)
  if (fixed_effects) {
    matching = c(matching, "from", "to")
  }
  # browser()
  preprocessed_tmp = preprocessed_tmp[!is.na(preprocessed_tmp$event), ]
  # preprocessed_tmp[preprocessed_tmp$pair_id==543,]

  formula_1_0_new =  formula(paste(
    "~",
    paste(collapse = "+ ", preprocessed$preprocess_1_0$coef_names)
  ))
  formula_0_1_new =  formula(paste(
    "~",
    paste(collapse = "+ ", preprocessed$preprocess_0_1$coef_names)
  ))



  if (!simultaneous_interactions) {
    matching = c(matching, "avail")
  }
  matching = c(matching, "pair_id")
  preprocessed_tmp$weight = 1
  setDT(preprocessed_tmp)
  if (weighting) {
    preprocessed_tmp = preprocessed_tmp[, .(weight = sum(weight)), by = c(matching)]
  }
  if (estimate != "Blockwise") {
    if (fixed_effects) {
      fixed_effect = matrix(
        data = 0,
        nrow = nrow(preprocessed_tmp),
        ncol = n_nodes
      )
      fixed_effect[cbind(rep(1:nrow(fixed_effect), times = 2),
                         c(preprocessed_tmp$from, preprocessed_tmp$to))] = 1
      colnames(fixed_effect) = paste0("effect_", 1:n_nodes)
      preprocessed_tmp = cbind(preprocessed_tmp, fixed_effect)

      formula_1_0_new = update(formula_1_0_new, new = paste(
        "~ . -1-intercept +",
        paste0(" effect_", 1:n_nodes, " ", collapse = "+")
      ))
      formula_0_1_new = update(formula_0_1_new, new =  paste(
        "~ . -1 -intercept +",
        paste0(" effect_", 1:n_nodes, " ", collapse = "+")
      ))
    }
  }


  if (estimate != "Blockwise") {
    if (!is.null(time_changepoints)) {
      preprocessed_tmp$time_cat = cut(
        preprocessed_tmp$time_new,
        breaks = c(-1, time_changepoints, Inf),
        labels = c("Beg", labels_changepoints)
      )
      preprocessed_tmp = cbind(preprocessed_tmp,
                               model.matrix( ~ time_cat, preprocessed_tmp))

      matching = c(matching, paste0("time_cat", levels(preprocessed_tmp$time_cat)[-1]))

      formula_1_0_new = update(formula_1_0_new, new = paste(
        "~ . -1 +",
        paste0(
          " time_cat",
          levels(preprocessed_tmp$time_cat)[-1],
          " ",
          collapse = "+"
        )
      ))
      formula_0_1_new = update(formula_0_1_new, new = paste(
        "~ . -1 +",
        paste0(
          " time_cat",
          levels(preprocessed_tmp$time_cat)[-1],
          " ",
          collapse = "+"
        )
      ))
    }

  }
  # browser()
  # Split the data into two parts
  data_1_0 = preprocessed_tmp[preprocessed_tmp$status == 1, ]
  data_0_1 = preprocessed_tmp[preprocessed_tmp$status == 0, ]
  # return(data_0_1)
  # Delete all rows where the event is not available (only if no simultaneous interactions are possible)
  if (!simultaneous_interactions) {
    data_0_1 = data_0_1[data_0_1$avail, ]
  }

  # What to do if the semiparametric estimation is chosen:
  if (semiparametric) {
    model_1_0 = survival::coxph(
      update(formula_1_0_new, new = "survival::Surv(time = time, time2 = time_new,event = event)~. - intercept"),
      data = data_1_0
    )
    model_0_1 = survival::coxph(
      update(formula_0_1_new, new = "survival::Surv(time = time, time2 = time_new,event = event,type = 'counting')~ . - intercept"),
      data = data_0_1
    )
  } else {
    if (estimate != "Blockwise") {
      if (is.null(coef_1_0)) {
        coefs_1_0 <- get_start_coefs(
          formula = formula_1_0,
          n_nodes = n_nodes,
          fixed_effects = fixed_effects,
          time_changepoints = time_changepoints
        )
        coef_1_0 <- c(coefs_1_0$coef_nonpop,
                      coefs_1_0$coef_pop,
                      coefs_1_0$coef_time)
      }
      if (is.null(coef_0_1)) {
        coefs_0_1 <- get_start_coefs(
          formula = formula_0_1,
          n_nodes = n_nodes,
          fixed_effects = fixed_effects,
          time_changepoints = time_changepoints
        )
        coef_0_1 <- c(coefs_0_1$coef_nonpop,
                      coefs_0_1$coef_pop,
                      coefs_0_1$coef_time)
      }
      if(estimate == "NR"){
        if(estimate_0_1){
          model_0_1 <- tryCatch({
            formula_tmp <- update(formula_0_1_new, new = "event ~ . -1")
            environment(formula_tmp) <- environment()
            mm <- model.matrix(formula_tmp, data_0_1)
            glm.fit(mm,
                    y = data_0_1$event,
                    family = poisson(),
                    offset = data_0_1$offset,
                    weights = data_0_1$weight,
                    start = coef_0_1)
          }, error = function(e) {
            formula_tmp <- update(formula_0_1_new, new = "event ~ . -1")
            environment(formula_tmp) <- environment()
            mm <- model.matrix(formula_tmp, data_0_1)
            return(glm.fit(mm,
                           y = data_0_1$event,
                           family = poisson(),
                           offset = data_0_1$offset,
                           weights = data_0_1$weight))
          })
          data_0_1$prediction <- as.vector(exp(model_0_1$coefficients%*%t(model.matrix(formula_tmp, data_0_1))))
          model_0_1$data <- data_0_1
          class(model_0_1) <- "dem.nr"
        }
        else {model_0_1 = NULL}
        if(estimate_1_0){
          model_1_0 <- tryCatch({
            formula_tmp <- update(formula_1_0_new, new = "event ~ . -1")
            environment(formula_tmp) <- environment()
            mm <- model.matrix(formula_tmp, data_1_0)
            glm.fit(mm,
                    y = data_1_0$event,
                    family = poisson(),
                    offset = data_1_0$offset,
                    weights = data_1_0$weight,
                    start = coef_1_0)
          }, error = function(e) {
            formula_tmp <- update(formula_1_0_new, new = "event ~ . -1")
            environment(formula_tmp) <- environment()
            mm <- model.matrix(formula_tmp, data_1_0)
            return(glm.fit(mm,
                           y = data_1_0$event,
                           family = poisson(),
                           offset = data_1_0$offset,
                           weights = data_1_0$weight))
          })
          data_1_0$prediction <- as.vector(exp(model_1_0$coefficients%*%t(model.matrix(formula_tmp, data_1_0))))
          model_1_0$data <- data_1_0

          class(model_1_0) <- "dem.nr"
        } else {
          model_1_0 <- NULL
        }

      } else if (estimate == "GD"){
        if(estimate_0_1){
          X <- model.matrix(update(formula_0_1_new, new = "event ~ .+ offset(offset) -1"),data = data_0_1)
          model_0_1 <- gd_estimation(X = X,
                                     y = data_0_1$event,
                                     coef = coef_0_1,
                                     offset = data_0_1$offset,
                                     max_iter = it_max,tol = tol)

        } else {
          model_0_1 <- NULL
        }
        if(estimate_1_0){
          X <- model.matrix(update(formula_1_0_new, new = "event ~ .+ offset(offset) -1"),data = data_1_0)
          model_1_0 <- gd_estimation(X = X,
                                     y = data_1_0$event,
                                     coef = coef_1_0,
                                     offset = data_1_0$offset)
        } else {
          model_1_0 <- NULL
        }

      }
    } else {
      indicators_0_1 <- match(attr(terms(formula_0_1_new), "term.labels"), names(data_0_1))
      indicators_1_0 <- match(attr(terms(formula_1_0_new), "term.labels"), names(data_1_0))
      if (is.null(coef_1_0)) {
        coefs_1_0 <- get_start_coefs(
          formula = formula_1_0,
          n_nodes = n_nodes,
          fixed_effects = fixed_effects,
          time_changepoints = time_changepoints
        )
        coefs_nonpop_1_0 <- coefs_1_0$coef_nonpop
        coefs_pop_1_0 <- coefs_1_0$coef_pop
        coefs_time_1_0 <- coefs_1_0$coef_time
      } else {
        # Save the number of terms in the desired formula
        number_suff <- length(attr(terms(formula_1_0), "term.labels"))
        if (length(coef_1_0) -
            number_suff -
            n_nodes - length(time_changepoints) != 0) {
          stop("Wrong number of coefficients!")
        } else {
          coefs_nonpop_1_0 <- coef_1_0[1:number_suff]
          coefs_pop_1_0 <- coef_1_0[(number_suff + 1):(number_suff + n_nodes)]
          if (length(time_changepoints) > 0) {
            coefs_time_1_0 <- coef_1_0[(number_suff + 1 + n_nodes):length(coef_1_0)]
          }

        }
      }
      if (is.null(coef_0_1)) {
        coefs_0_1 <- get_start_coefs(
          formula = formula_0_1,
          n_nodes = n_nodes,
          fixed_effects = fixed_effects,
          time_changepoints = time_changepoints
        )
        coefs_nonpop_0_1 <- coefs_0_1$coef_nonpop
        coefs_pop_0_1 <- coefs_0_1$coef_pop
        coefs_time_0_1 <- coefs_0_1$coef_time
      } else {
        # Save the number of terms in the desired formula
        number_suff <- length(attr(terms(formula_0_1), "term.labels"))
        if (length(coef_0_1) -
            number_suff -
            n_nodes - length(time_changepoints) != 0) {
          stop("Wrong number of coefficients!")
        } else {
          coefs_nonpop_0_1 <- coef_0_1[1:number_suff]
          coefs_pop_0_1 <- coef_0_1[(number_suff + 1):(number_suff + n_nodes)]
          if (length(time_changepoints) > 0) {
            coefs_time_0_1 <- coef_0_1[(number_suff + 1 + n_nodes):length(coef_0_1)]
          }
        }
      }
      if (!is.null(time_changepoints)) {
        if(estimate_0_1){
          model_0_1 <- estimate_mmt(
            data = data_0_1,
            indicators = indicators_0_1,
            it_max = it_max,
            n_nodes = n_nodes,
            tol = tol,
            accelerated = accelerated,
            labels_changepoints = labels_changepoints,
            time_changepoints = time_changepoints,
            subsample = subsample,
            verbose = verbose,
            est_pop = coefs_pop_0_1,
            est_nonpop = coefs_nonpop_0_1,
            est_time = coefs_time_0_1,
            estimate_pop = fixed_effects
          )
        } else {
          model_0_1 <- NULL
        }
        if(estimate_1_0){
          model_1_0 <- estimate_mmt(
            data = data_1_0,
            indicators = indicators_1_0,
            it_max = it_max,
            n_nodes = n_nodes,
            tol = tol,
            accelerated = accelerated,
            labels_changepoints = labels_changepoints,
            time_changepoints = time_changepoints,
            subsample = subsample,
            verbose = verbose,
            est_pop = coefs_pop_1_0,
            est_nonpop = coefs_nonpop_1_0,
            est_time = coefs_time_1_0
          )
        } else {
          model_1_0 <- NULL
        }



      } else {
        if(estimate_0_1){
          model_0_1 <- estimate_mm(
            data = data_0_1,
            verbose = verbose,
            subsample = subsample,
            indicators = indicators_0_1,
            it_max = it_max,
            n_nodes = n_nodes,
            tol = tol,
            accelerated = accelerated,
            est_pop = coefs_pop_0_1,
            est_nonpop = coefs_nonpop_0_1
          )
        } else {
          model_0_1 <- NULL
        }
        if(estimate_1_0){
          model_1_0 <- estimate_mm(
            data = data_1_0,
            verbose = verbose,
            subsample = subsample,
            indicators = indicators_1_0,
            it_max = it_max,
            n_nodes = n_nodes,
            tol = tol,
            accelerated = accelerated,
            est_pop = coefs_pop_1_0,
            est_nonpop = coefs_nonpop_1_0
          )
        } else {
          model_1_0 <- NULL
        }



      }
    }
  }
  res <- list(
    call = call,
    event_numbers = event_numbers,
    model_1_0 = model_1_0,
    model_0_1 = model_0_1,
    events = events,
    formula_0_1 = preprocessed$formula_0_1,
    formula_1_0 = preprocessed$formula_1_0,
    n_nodes = n_nodes,
    simultaneous_interactions = simultaneous_interactions
  )
  if(return_data){
    res$data_1_0 = data_1_0
    res$data_0_1 = data_0_1
  }
  class(res) <- "dem"
  return(res)
}

# if(k == max_iteration_outer){
#   non_converged = false;
# } else if ((arma::max(arma::vec {arma::norm(coefs.row(k)- coefs.row(k-1), 2),
#   abs((llh.at(k) -llh.at(k-1))/llh.at(k))})<tol) & !non_stop){
#   non_converged = false;
# }

# Estimate function for only some stats plus popularity and time effects
estimate_mmt <- function(data,
                         indicators,
                         it_max,
                         n_nodes,
                         tol = 1e-10,
                         accelerated = TRUE,
                         time_changepoints,
                         labels_changepoints,
                         subsample = 0.2,
                         verbose = FALSE,
                         est_pop,
                         est_nonpop,
                         est_time, estimate_pop = TRUE) {
  # Prepare the outcome
  time_slices <- cut(
    data$time_new,
    breaks = c(-Inf, time_changepoints, Inf),
    labels = c("Beg", labels_changepoints)
  )
  time_slices_from <- cut(
    data$time,
    breaks = c(-Inf, time_changepoints, Inf),
    labels = c("Beg", labels_changepoints)
  )
  time_names <- levels(time_slices)[-1]
  time_slices_from <- as.numeric(time_slices_from)
  time_slices <- as.numeric(time_slices)

  update_data_time <- get_data_time_alt(
    data =  cbind(
      time_slices_from,
      time_slices,
      data$time,
      data$time_new,
      0,
      data$event
    ),
    n_slices = length(time_names) +
      1,
    changepoints = c(time_changepoints)
  )



  indentifiable_time <- update_data_time[, 2] != 0
  if (sum(update_data_time[, 2] == 0) > 0) {
    warning(
      "There are time slices with no events. We will exclude them from the estimation and effectively assume that the baseline is constant in them."
    )
    labels_changepoints <- labels_changepoints[indentifiable_time]
    time_changepoints <- time_changepoints[indentifiable_time]
    est_time <- est_time[indentifiable_time]
    # Prepare the outcome
    if (!0 %in% labels_changepoints) {
      labels_changepoints <- c("Beg", labels_changepoints)
    } else {
      time_changepoints <- time_changepoints[time_changepoints != 0]
      est_time <- est_time[-1]
    }
    breaks <- c(-Inf, time_changepoints, Inf)
    time_slices <- cut(data$time_new, breaks = breaks, labels = labels_changepoints)
    time_slices_from <- cut(data$time, breaks = breaks, labels = labels_changepoints)
    time_names <- levels(time_slices)[-1]
    time_slices_from <- as.numeric(time_slices_from)
    time_slices <- as.numeric(time_slices)

    update_data_time <- get_data_time_alt(
      data =  cbind(
        time_slices_from,
        time_slices,
        data$time,
        data$time_new,
        0,
        data$event
      ),
      n_slices = length(time_names) +
        1,
      changepoints = c(time_changepoints)
    )

  }
  data$time_slices_from <- time_slices_from
  data$time_slices <- time_slices

  covarites <- as.matrix(data[, indicators, with = F])
  # Check if the model is an intercept model

  if ((ncol(covarites) == 1) &&
      (colnames(covarites) == "intercept")) {
    intercept_model <- TRUE
  } else {
    intercept_model <- FALSE
  }

  # est_pop <- rep(-5,n_nodes)
  est_pop_hist <- matrix(ncol = n_nodes, nrow = it_max)
  # est_nonpop <- numeric(ncol(covarites))
  est_nonpop_hist <- matrix(ncol = length(est_nonpop), nrow = it_max)
  # browser()
  # est_time <- numeric(length(time_names))
  est_time_hist <- matrix(ncol = length(est_time), nrow = it_max)
  est_pop_names <- paste0("effect_", 1:n_nodes)
  est_nonpop_names <- names(data)[indicators]
  # browser()
  offset_time <-   log(get_time_offset(
    data = cbind(time_slices_from, time_slices, time = data$time, time_new = data$time_new),
    est_time = exp(c(0, est_time)),
    changepoints = c(time_changepoints, max(data$time_new))
  ))
  # browser()
  # plot(exp(offset_time),exp(c(0, est_time)[time_slices]+ data$offset))

  offset_pop <- est_pop[data$from] + est_pop[data$to]
  if (intercept_model) {
    est_nonpop <- 0
  }
  offset_nonpop <- covarites %*% est_nonpop

  llh_hist <- numeric(it_max)
  prediction <- exp(offset_time+offset_pop + offset_nonpop)
  tmp_mat <- sweep(t(covarites), 2, prediction, "*")
  identifiable <- diag(tmp_mat %*% covarites) != 0
  # est_nonpop[!identifiable] <- 0



  for (it in 1:it_max) {
    # gc(full = TRUE)
    # if(it == 100){
    #   browser()
    # }


    if (verbose) {
      cat(it, "\n")
    }


    if (!intercept_model) {
      # llh_before_list <- c()
      # data$prediction <- prediction
      # data$llh_contribution <- unlist(lapply(1:nrow(data), function(i){
      #   eval_llh_pois(
      #     outcome = data$event[i],
      #     mean = data$prediction[i]
      #   )
      # }))
      # data_per_id <- split(data,factor(data$pair_id))
      # event_per_id <- split(data$event,factor(data$pair_id))
      # prediction_per_id <- split(prediction,factor(data$pair_id))
      # data_per_id[[10]][,-c(6,7,8,9,10)]

      # log(2) - log(5) +  dpois(x = 1, lambda = (5)*exp(0), log = TRUE)
      # dpois(x = 0, lambda = (3)*exp(0), log = TRUE) + dpois(x = 1, lambda = (2)*exp(0), log = TRUE)
      #
      # # browser()
      # for(i in 1:length(event_per_id)){
      #   llh_before_list[i] <- eval_llh_pois(outcome =event_per_id[[i]], mean = prediction_per_id[[i]])
      # }
      # browser()
      llh_before <- eval_llh_pois(outcome = data$event, mean = prediction)
      est_nonpop <- update_nonpop(
        data = data,
        covarites = covarites,
        est_nonpop = est_nonpop,
        prediction = prediction,
        identifiable = identifiable
      )

      llh_after <- eval_llh_pois(
        outcome = data$event,
        mean = exp(offset_pop +
                     covarites %*% est_nonpop + offset_time)
      )

      if (is.nan(llh_after)) {
        llh_after <- -Inf
        est_nonpop <- rep(0, length(est_nonpop))
      }
      # done <- FALSE
      if (llh_before > llh_after) {
        gc(full = TRUE)
        subset <- sample(nrow(covarites), size = nrow(covarites) * subsample)
        model_nonpop <- suppressWarnings(
          glm.fit(
            x = covarites[subset, ],
            y = data$event[subset],
            intercept = FALSE,
            offset = (offset_pop +
                        offset_time)[subset],
            family = poisson(),
            control = glm.control(maxit = 1)
          )
        )
        est_nonpop <- model_nonpop$coefficients
        est_nonpop[is.na(est_nonpop)] <- 0
        rm(model_nonpop)
        gc(full = TRUE)
        llh_after <- eval_llh_pois(
          outcome = data$event,
          mean = exp(offset_pop +
                       covarites %*% est_nonpop + offset_time)
        )

        if (is.nan(llh_after)) {
          llh_after <- -Inf
          est_nonpop <- rep(0, length(est_nonpop))
        }

        if (llh_before < llh_after) {

        } else{
          model_nonpop <- suppressWarnings(glm.fit(
            x = covarites[subset, ],
            y = data$event[subset],
            offset = (offset_pop +
                        offset_time)[subset],
            family = poisson()
          ))
          est_nonpop <- model_nonpop$coefficients
          est_nonpop[is.na(est_nonpop)] <- 0

          rm(model_nonpop)
          # gc(full = TRUE)
          # model <- sgd(data$event ~ .+offset(data$offset+offset_pop +offset_time)-1, data = data.frame(covarites),
          #     model = "glm", model.control = list(family = "poisson"),
          #     sgd.control = list( npasses = 10))
          # est_nonpop <- model$coefficients

          llh_after <- eval_llh_pois(
            outcome = data$event,
            mean = exp(offset_pop +
                         covarites %*% est_nonpop + offset_time)
          )
          # done <- TRUE
        }
      }
      if (sum(is.infinite(est_nonpop)) > 0) {
        browser()
      }
      if (sum(is.na(est_nonpop)) > 0) {
        browser()
      }

      # prediction <- exp(offset_pop + covarites %*% est_nonpop + offset_time)
      # llh_after <- eval_llh_pois(outcome = data$event, mean = prediction)
      # cat("1 Likelihood change ",
      #     round(llh_after - llh_before, 5),
      #     "\n")

    } else {
      est_nonpop <- 0
    }

    est_nonpop_hist[it, ] <- est_nonpop
    offset_nonpop <- covarites %*% est_nonpop
    data$prediction_nonpop <- exp(offset_nonpop)

    if(estimate_pop){
      ind_issue <- which(is.infinite(data$prediction_nonpop))
      if (length(ind_issue) > 0) {
        data$prediction_nonpop[ind_issue] <- max(data$prediction_nonpop[-ind_issue])
      }
      update_data <- get_data_pop(n_nodes = n_nodes, data = as.matrix(cbind(
        data$from,
        data$to,
        data$event,
        exp(offset_nonpop + offset_time)
      )))

      if (accelerated) {
        est_pos <- update_pop(
          update_data = as.matrix(update_data),
          est_pop = est_pop,
          n_nodes = n_nodes
        )
        est_pos_pos <- update_pop(
          update_data = as.matrix(update_data),
          est_pop = est_pos,
          n_nodes = n_nodes
        )
        r <- est_pos - est_pop
        v <- (est_pos_pos - est_pos) - r
        alpha <- -sqrt(sum(r^2)) / sqrt(sum(v^2))
        coef_prime <- est_pop - 2 * alpha * r + alpha^2 * v
        est_pop_acc <- update_pop(
          update_data = as.matrix(update_data),
          est_pop = coef_prime,
          n_nodes = n_nodes
        )

        # est_pop_acc <- (1-c)*est_pos + c*est_pos^2
        offset_pop_acc <- est_pop_acc[data$from] + est_pop_acc[data$to]
        prediction_acc <- exp(offset_pop_acc + offset_nonpop + offset_time)
        llh_acc <- eval_llh_pois(outcome = data$event, mean = prediction_acc)
        est_pop_mm <- update_pop(
          update_data = as.matrix(update_data),
          est_pop = est_pop,
          n_nodes = n_nodes
        )
        offset_pop_mm <- est_pop_mm[data$from] + est_pop_mm[data$to]
        prediction_mm <- exp(offset_pop_mm + offset_nonpop + offset_time)
        llh_mm <- eval_llh_pois(outcome = data$event, mean = prediction_mm)
        if (llh_acc > llh_mm) {
          # cat("Accelerated\n")
          est_pop <- est_pop_acc
        } else {
          est_pop <- est_pop_mm
        }
      }
      else {
        # prediction <- exp(offset_pop + offset_nonpop + offset_time)
        # llh_before <- eval_llh_pois(outcome = data$event, mean = prediction)
        est_pop <- update_pop(
          update_data = as.matrix(update_data),
          est_pop = est_pop,
          n_nodes = n_nodes
        )
        # prediction <- exp(est_pop[data$from] + est_pop[data$to] + offset_nonpop + offset_time)
        # llh_after <- eval_llh_pois(outcome = data$event, mean = prediction)
        # if(it == 100){
        #   browser()
        # }
        # cat("2 Likelihood change ",
        #     round(llh_after - llh_before, 5),
        #     "\n")
      }
      offset_pop <- est_pop[data$from] + est_pop[data$to]
      if (sum(is.nan(est_pop)) > 0) {
        browser()
      }
    }
    est_pop_hist[it, ] <- est_pop

    # tmp <- data.table(cbind(time_slices, data$event,
    #       exp(data$offset + offset_nonpop + offset_pop)))
    # names(tmp) <- c("time","event","pred")
    # alt <- tmp[,.(event = sum(event),
    #        pred = sum(pred)),by = c("time")]
    # prediction <- exp(data$offset + offset_pop + offset_nonpop + offset_time)
    # llh_before <- eval_llh_pois(outcome = data$event, mean = prediction)


    # update_data_time <- get_data_time(
    #   data =  cbind(
    #     time_slices,
    #     data$event,
    #     exp(data$offset + offset_nonpop + offset_pop)
    #   ),
    #   n_slices = length(est_time) +
    #     1
    # )
    # set.seed(123)
    # est_pop <- rnorm(length(est_pop), mean = -1)
    # est_nonpop <- rnorm(length(est_nonpop), mean = -1)
    # offset_pop <- est_pop[data$from] + est_pop[data$to]
    # offset_nonpop <- covarites %*% est_nonpop
    update_data_time <- get_data_time_alt(
      data =  cbind(
        time_slices_from,
        time_slices,
        data$time,
        data$time_new,
        exp(offset_nonpop + offset_pop),
        data$event
      ),
      n_slices = length(est_time) + 1,
      changepoints = c(time_changepoints)
    )

    est_time <- log(update_data_time[, 2] / update_data_time[, 3])
    if (sum(is.infinite(est_time)) > 0) {
      browser()
    }
    if (sum(is.na(est_time)) > 0) {
      browser()
    }
    # prediction <- exp(data$offset + offset_pop + offset_nonpop + c(0,est_time)[time_slices])
    # llh_after <- eval_llh_pois(outcome = data$event, mean = prediction)
    # cat("3 Likelihood change ",round(llh_after - llh_before,5),"\n")
    #
    # est_time_hist[it,] <- est_time
    #
    # prediction <- exp(data$offset + offset_pop + offset_nonpop + offset_time)
    # llh_before <- eval_llh_pois(outcome = data$event, mean = prediction)
    # model_time <- glm.fit(x = preprocessed_time,y = data$event,
    #                                          offset = data$offset+offset_pop + offset_nonpop,
    #                                          family = poisson())
    # prediction <- exp(data$offset + offset_pop + offset_nonpop + c(0,model_time$coefficients)[time_slices])
    # llh_after <- eval_llh_pois(outcome = data$event, mean = prediction)
    #
    # model_time$coefficients

    # browser()
    est_time_hist[it, ] <- est_time
    offset_time <-   log(get_time_offset(
      data = cbind(time_slices_from, time_slices, data$time, data$time_new),
      est_time = exp(c(0, est_time)),
      changepoints = c(time_changepoints, max(data$time_new))
    ))


    prediction <- exp(offset_pop + offset_nonpop + offset_time)

    ind_issue <- which(is.infinite(prediction))
    if (length(ind_issue) > 0) {
      # cat("Infinite predictions\n")
      prediction[ind_issue] <- max(prediction[-ind_issue])
    }
    llh_hist[it] <- eval_llh_pois(outcome = data$event, mean = prediction)

    if (is.nan(llh_hist[it])) {
      browser()
    }
    if (verbose) {
      # cat("3 Likelihood change ",
      #     round(llh_hist[it] - llh_after, 5),
      #     "\n")
      # if(round(llh_hist[it] - llh_after,5)<0){
      #   browser()
      # }
      cat("Likelihood ", round(llh_hist[it], 3), "\n")
    }

    if (it > 1) {
      # l2 nrom of all coef changes
      part_1 <- sqrt(sum((
        est_pop_hist[it, ] - est_pop_hist[it - 1, ]
      )^2) +
        sum((
          est_nonpop_hist[it, ] - est_nonpop_hist[it - 1, ]
        )^2) +
        sum((
          est_time_hist[it, ] - est_time_hist[it - 1, ]
        )^2))
      # Rel likelihood changes
      part_2 <- abs(llh_hist[it] - llh_hist[it - 1]) / abs(llh_hist[it])


      val <- max(part_1,part_2)
      if (verbose) {
        cat("Convergence criterion ", round(val, 5), "\n")
      }
      if (is.nan(val)) {
        browser()
      }
      if (val < tol) {
        if (verbose) {
          cat("Converged after", it, "iterations\n")
        }
        break
      }
    }
  }
  # browser()
  data_tmp <- as.matrix(cbind(
    data$from,
    data$to,
    exp(offset_nonpop + offset_pop + offset_time),
    covarites
  ))
  information <- get_A_B_C_D_E_F_exact(
    data = data_tmp,
    n_nodes = n_nodes,
    time_slices = time_slices,
    n_slices = length(unique(time_slices))
  )
  which_identifiable_pop <- diag(information$B_mat) != 0
  information$D_mat <- information$D_mat[which_identifiable_pop, , drop = FALSE]
  information$F_mat <- information$F_mat[which_identifiable_pop, , drop = FALSE]
  information$B_mat <- information$B_mat[which_identifiable_pop, which_identifiable_pop, drop = FALSE]
  # B_inv <- tryCatch({
  #   solve(information$B_mat)
  # }, error = function(e) {
  #   return(MASS::ginv(information$B_mat))
  # })
  tmp <- sweep(information$F_mat, 2, 1 / information$C_mat, "*")
  Q_2 <- information$B_mat - tmp %*% t(information$F_mat)
  Q_2_inv <- tryCatch({
    solve(Q_2)
  }, error = function(e) {
    return(MASS::ginv(Q_2))
  })
  Y_inv_11 <-  t(tmp) %*% Q_2_inv %*% tmp
  diag(Y_inv_11) <- 1 / information$C_mat + diag(Y_inv_11)
  Y_inv_12 <- -t(tmp) %*% Q_2_inv
  fisher_info <- information$A_mat -
    (information$E_mat %*% Y_inv_11 + t(information$D_mat) %*% t(Y_inv_12)) %*%
    t(information$E_mat) -
    (information$E_mat %*% Y_inv_12 + t(information$D_mat) %*% Q_2_inv) %*%
    information$D_mat

  which_diag_zero <- diag(fisher_info) == 0
  diag(fisher_info)[which_diag_zero] <- 0.000000001

  fisher_info_identifiable <- fisher_info[identifiable, identifiable]
  covariance_non_identifiable <- solve(fisher_info_identifiable)
  covariance_non <- matrix(NA,
                           ncol = nrow(fisher_info),
                           nrow = nrow(fisher_info))
  covariance_non[identifiable, identifiable] <- covariance_non_identifiable
  est_nonpop[!identifiable] <- NA
  if (!intercept_model) {
    est_nonpop_hist[, !identifiable] <- NA
  }
  est_pop <- as.vector(est_pop)
  names(est_pop) <- est_pop_names
  colnames(est_pop_hist) <- est_pop_names
  names(est_nonpop) <- est_nonpop_names
  if (!intercept_model) {
    colnames(est_nonpop_hist) <- est_nonpop_names
  }
  names(est_time) <- paste0("time_", time_names)
  colnames(est_time_hist) <- time_names
  data$prediction <- prediction
  data$offset_time <- offset_time


  llh = calc_llh_scaled(pred = data$prediction,
                                     delta = data$event,
                                     pair_id =  data$pair_id)
  res <- list(
    est_pop = est_pop,
    est_pop_hist = est_pop_hist[1:it, ],
    est_nonpop = est_nonpop,
    est_nonpop_hist = est_nonpop_hist[1:it, ],
    est_time = est_time,
    est_time_hist = est_time_hist[1:it, ],
    covariance_nonpop = covariance_non,
    llh = llh,
    llh_hist = llh_hist[1:it]-(llh_hist[it] - llh)
  )
  class(res) <- "dem.mm"
  res$data <- data
  return(res)
}

#' Summary of DEM Model Results
#'
#' This function provides a summary of a dynamic estimation model (DEM) for network event data.
#' It includes the model call, estimation results for incidence intensity (0 -> 1) and
#' duration intensity (1 -> 0), as well as AIC and BIC statistics for model comparison.
#'
#' @param object An object of class "dem" generated by the \code{\link{dem}} function.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A list with the following components:
#' \item{Incidence}{A summary of the model estimating incidence intensity (0 -> 1 events).}
#' \item{Duration}{A summary of the model estimating duration intensity (1 -> 0 events).}
#' \item{AIC}{The Akaike Information Criterion (AIC) for the DEM model.}
#' \item{BIC}{The Bayesian Information Criterion (BIC) for the DEM model.}
#'
#' @details
#' This function calculates summary statistics for the DEM model results, displaying key
#' coefficients and model fit metrics. For models estimated with the "dem.mm" class, it prints
#' summary information directly. For models estimated with alternative methods, it rounds the
#' coefficients before printing. It also computes AIC and BIC for the model, based on either
#' maximum likelihood or an approximation for MM-estimated models.
#'
#' @examples
#' # Assuming `dem_result` is a "dem" class object from `dem`
#' summary_result <- summary.dem(dem_result)
#'
#' @seealso \code{\link{dem}}
#' @method summary dem
#' @export
summary.dem <- function(object, ...) {
  dot_args <- list(...)
  if ("verbose" %in% names(dot_args)) {
    verbose <- dot_args$verbose
  } else {
    verbose <- TRUE
  }
  if (verbose) {
    cat("Call:\n",
        paste(
          deparse(object$call),
          sep = "\n",
          collapse = "\n"
        ),
        "\n\n",
        sep = "")
    cat("Results for Incidence Intensity (0 -> 1): \n\n")
  }
  if (length(object$model_0_1) != 0) {
    tmp_est_incidence <- summary(object$model_0_1)
    if(class(object$model_0_1) == "coxph"){
      tmp_est_incidence <- round(tmp_est_incidence$coefficients, digits = 3)
    }
    if (verbose) {
      print(tmp_est_incidence, row.names = FALSE)
    }
  }
  if (length(object$model_1_0) != 1) {
    if (verbose) {
      cat("\nResults for Duration Intensity (1 -> 0): \n\n")
    }
    tmp_est_duration <- summary(object$model_1_0)
    if(class(object$model_1_0) == "coxph"){
      tmp_est_duration <- round(tmp_est_duration$coefficients, digits = 3)
    }
    if (verbose) {
      print(tmp_est_duration)
    }
  }
  if ((length(object$model_0_1) != 1) &
      (length(object$model_1_0) != 1)) {
    if ("dem.mm" %in% class(object$model_1_0)) {
      aic_0_1 <- 2 * (length(object$model_0_1$est_nonpop) + length(object$model_0_1$est_time)+ length(object$model_0_1$est_pop))- 2 * object$model_0_1$llh
      # cat(aic_0_1,"\n")
      aic_1_0 <- 2 * (length(object$model_1_0$est_nonpop) + length(object$model_1_0$est_time)+ length(object$model_1_0$est_pop))- 2 * object$model_1_0$llh
      # cat(aic_1_0,"\n")
      bic_0_1 <- 2 * log(object$event_numbers[1]) - 2 * object$model_0_1$llh
      bic_1_0 <- 2 * log(object$event_numbers[2]) - 2 * object$model_1_0$llh
    } else {
      aic_0_1 <- 2 * (length(object$model_0_1$est_nonpop) + length(object$model_0_1$est_time)+ length(object$model_0_1$est_pop)) - 2 * logLik(object$model_0_1)[1]
      aic_1_0 <- 2 * (length(object$model_1_0$est_nonpop) + length(object$model_1_0$est_time)+ length(object$model_1_0$est_pop)) - 2 * logLik(object$model_1_0)[1]
      bic_0_1 <- 2 * log(object$event_numbers[1]) - 2 * logLik(object$model_0_1)[1]
      bic_1_0 <- 2 * log(object$event_numbers[2]) - 2 * logLik(object$model_1_0)[1]
    }
    if (verbose) {
      cat("\nAIC:", aic_0_1 + aic_1_0, "BIC: ", bic_0_1 + bic_1_0)
    }

    AIC <- aic_0_1 + aic_1_0
    BIC <- bic_0_1 + bic_1_0
  }

  if (!exists("tmp_est_duration")) {
    tmp_est_duration <- NA
    AIC <- NA
    BIC <- NA
  }
  if (!exists("tmp_est_incidence")) {
    tmp_est_incidence <- NA
    AIC <- NA
    BIC <- NA
  }

  res <- list(
    Incidence = tmp_est_incidence,
    Duration = tmp_est_duration,
    AIC = AIC,
    aic_0_1 = aic_0_1,
    aic_1_0 = aic_1_0,
    BIC = BIC
  )
  invisible(res)
}

#' @export
get_residuals <- function(models, get_0_1 = TRUE, get_1_0 = TRUE ){
  if(!is.null(models$model_0_1$data)){
    resid_data_0_1 <- models$model_0_1$data[, {
      cum_lambda <- cumsum(prediction)
      event_vals <- cum_lambda[event == 1]
      final_val <- tail(cum_lambda, 1)

      if (length(event_vals) > 0) {
        event_resids <- diff(c(0, event_vals))
        status_vec   <- rep(1, length(event_resids))
        tail_resid   <- final_val - tail(event_vals, 1)
        if(tail_resid ==0){
          list(
            residual = c(event_resids),
            status   = c(status_vec)
          )
        } else {
          list(
            residual = c(event_resids, tail_resid),
            status   = c(status_vec, 0)
          )
        }


      } else {
        list(
          residual = final_val,
          status   = 0
        )
      }
    }, by = pair_id]
  }

  if(!is.null(models$model_1_0$data)){
    resid_data_1_0 <- models$model_1_0$data[, {
      cum_lambda <- cumsum(prediction)
      event_vals <- cum_lambda[event == 1]
      final_val <- tail(cum_lambda, 1)

      if (length(event_vals) > 0) {
        event_resids <- diff(c(0, event_vals))
        status_vec   <- rep(1, length(event_resids))
        tail_resid   <- final_val - tail(event_vals, 1)
        if(tail_resid ==0){
          list(
            residual = c(event_resids),
            status   = c(status_vec)
          )
        } else {
          list(
            residual = c(event_resids, tail_resid),
            status   = c(status_vec, 0)
          )
        }

      } else {
        list(
          residual = final_val,
          status   = 0
        )
      }
    }, by = pair_id]
    resid_data <- data.frame(
      residual = c(resid_data_0_1$residual, resid_data_1_0$residual),
      status   = c(resid_data_0_1$status, resid_data_1_0$status)
    )
  } else {
    resid_data <- data.frame(
      residual = c(resid_data_0_1$residual),
      status   = c(resid_data_0_1$status)
    )
  }



  km_fit <- survival::survfit(survival::Surv(residual, status) ~ 1, data = resid_data)

  plot_data <- data.frame(
    time = km_fit$time,
    surv = km_fit$surv,
    lower = km_fit$lower,
    upper = km_fit$upper,
    theoretical = exp(-km_fit$time)
  )
  return(plot_data)
}



#' Summary of DEM Model Results for MM Estimation
#'
#' Provides a summary table of estimates, standard errors, t-values, and p-values
#' for a DEM model estimated using the MM (Method of Moments) approach.
#'
#' @param object An object of class "dem.mm" produced by a DEM model using MM estimation.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A matrix with four columns:
#' \item{Estimate}{Estimated coefficient values.}
#' \item{Std. Error}{Standard errors of the estimates.}
#' \item{t value}{t-values for the significance of each coefficient.}
#' \item{Pr(>|t|)}{Two-sided p-values for testing each coefficient against zero.}
#'
#' @details
#' This function extracts estimates and computes standard errors, t-values, and p-values
#' for each parameter in the DEM model estimated by the MM method. The p-values are
#' calculated based on the standard normal distribution.
#' @seealso \code{\link{dem}}, \code{\link{summary.dem}}
#' @method summary dem.mm
#' @export
summary.dem.mm <- function(object, ...) {
  est <- object$est_nonpop
  stderr <- sqrt(diag(object$covariance_nonpop))
  tvalue <- est / stderr
  pvalue <- 2 * pnorm(-abs(tvalue))
  coef_table <- cbind(est, stderr, tvalue, pvalue)
  colnames(coef_table) <- c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
  return(round(coef_table, 3))
}

#' @method summary dem.nr
#' @export
summary.dem.nr <- function(object, ...) {
  est <- object$coefficients
  p <- object$rank
  p1 <- 1L:p
  Qr <- object$qr
  covmat.unscaled <- chol2inv(Qr$qr[p1, p1, drop = FALSE])
  stderr <- sqrt(diag(covmat.unscaled))
  tvalue <- est / stderr
  pvalue <- 2 * pnorm(-abs(tvalue))
  coef_table <- cbind(est, stderr, tvalue, pvalue)
  colnames(coef_table) <- c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
  return(round(coef_table, 3))
}

#' @method logLik dem.mm
#' @export
logLik.dem.mm <- function(object, ...) {
  return(object$llh)
}

#' @method logLik dem.nr
#' @export
logLik.dem.nr <- function(object, ...) {
  return(sum(dpois(lambda = object$fitted.values, log = TRUE, x = object$y)))
}

# Estimate function for only some stats plus popularity but no time effects
estimate_mm <- function(data,
                        indicators,
                        it_max,
                        n_nodes,
                        tol = 1e-10,
                        accelerated,
                        verbose,
                        subsample,
                        est_pop,
                        est_nonpop) {
  cat(nrow(data), "rows in the data\n")

  covarites <- as.matrix(data[, indicators, with = F])
  est_pop_hist <- matrix(ncol = n_nodes, nrow = it_max)
  # est_nonpop <- numeric(ncol(covarites))
  est_nonpop_hist <- matrix(ncol = length(est_nonpop), nrow = it_max)
  offset_pop <- est_pop[data$from] + est_pop[data$to]
  offset_nonpop <- covarites %*% est_nonpop
  llh_hist <- numeric(it_max)

  est_pop_names <- paste0("effect", 1:n_nodes)
  est_nonpop_names <- names(data)[indicators]


  prediction <- exp(data$offset + offset_pop + offset_nonpop)
  tmp_mat <- sweep(t(covarites), 2, prediction, "*")
  identifiable <- diag(tmp_mat %*% covarites) != 0
  est_nonpop[!identifiable] <- 0

  for (it in 1:it_max) {
    if (verbose) {
      cat(it, "\n")
    }
    llh_before <- eval_llh_pois(
      outcome = data$event,
      mean = exp(data$offset + offset_pop +
                   covarites %*% est_nonpop)
    )

    est_nonpop <- update_nonpop(
      data = data,
      covarites = covarites,
      est_nonpop = est_nonpop,
      prediction = prediction,
      identifiable = identifiable
    )

    llh_after <- eval_llh_pois(
      outcome = data$event,
      mean = exp(data$offset + offset_pop +
                   covarites %*% est_nonpop)
    )

    if (is.nan(llh_after)) {
      llh_after <- -Inf
      est_nonpop <- rep(0, length(est_nonpop))
    }
    # done <- FALSE
    if (llh_before > llh_after) {
      gc(full = TRUE)
      subset <- sample(nrow(covarites), size = nrow(covarites) * subsample)
      model_nonpop <- suppressWarnings(
        glm.fit(
          x = covarites[subset, ],
          y = data$event[subset],
          intercept = FALSE,
          offset = (data$offset + offset_pop)[subset],
          family = poisson(),
          control = glm.control(maxit = 1)
        )
      )
      est_nonpop <- model_nonpop$coefficients
      est_nonpop[is.na(est_nonpop)] <- 0
      rm(model_nonpop)
      gc(full = TRUE)
      llh_after <- eval_llh_pois(
        outcome = data$event,
        mean = exp(data$offset + offset_pop +
                     covarites %*% est_nonpop)
      )

      if (is.nan(llh_after)) {
        llh_after <- -Inf
        est_nonpop <- rep(0, length(est_nonpop))
      }

      if (llh_before < llh_after) {

      } else{
        model_nonpop <- suppressWarnings(glm.fit(
          x = covarites[subset, ],
          y = data$event[subset],
          offset = (data$offset +
                      offset_pop)[subset],
          family = poisson()
        ))
        est_nonpop <- model_nonpop$coefficients
        est_nonpop[is.na(est_nonpop)] <- 0

        rm(model_nonpop)
        llh_after <- eval_llh_pois(
          outcome = data$event,
          mean = exp(data$offset + offset_pop +
                       covarites %*% est_nonpop)
        )
        # done <- TRUE
      }
    }
    if (sum(is.infinite(est_nonpop)) > 0) {
      browser()
    }
    if (sum(is.na(est_nonpop)) > 0) {
      browser()
    }

    # prediction <- exp(data$offset + offset_pop + covarites%*%est_nonpop + offset_time)
    # llh_after <- eval_llh_pois(outcome = data$event, mean = prediction)
    # cat("1 Likelihood change ",round(llh_after - llh_before,5),"\n")
    est_nonpop_hist[it, ] <- est_nonpop

    offset_nonpop <- covarites %*% est_nonpop
    data$prediction_nonpop <- exp(data$offset + offset_nonpop)
    ind_issue <- which(is.infinite(data$prediction_nonpop))
    if (length(ind_issue) > 0) {
      data$prediction_nonpop[ind_issue] <- max(data$prediction_nonpop[-ind_issue])
    }
    update_data <- get_data_pop(n_nodes = n_nodes, data = as.matrix(cbind(
      data$from,
      data$to,
      data$event,
      exp(data$offset + offset_nonpop)
    )))

    if (accelerated) {
      est_pos <- update_pop(
        update_data = as.matrix(update_data),
        est_pop = est_pop,
        n_nodes = n_nodes
      )
      est_pos_pos <- update_pop(
        update_data = as.matrix(update_data),
        est_pop = est_pos,
        n_nodes = n_nodes
      )
      r <- est_pos - est_pop
      v <- (est_pos_pos - est_pos) - r
      alpha <- -sqrt(sum(r^2)) / sqrt(sum(v^2))
      coef_prime <- est_pop - 2 * alpha * r + alpha^2 * v
      est_pop_acc <- update_pop(
        update_data = as.matrix(update_data),
        est_pop = coef_prime,
        n_nodes = n_nodes
      )

      # est_pop_acc <- (1-c)*est_pos + c*est_pos^2
      offset_pop_acc <- est_pop_acc[data$from] + est_pop_acc[data$to]
      prediction_acc <- exp(data$offset + offset_pop_acc + offset_nonpop)
      llh_acc <- eval_llh_pois(outcome = data$event, mean = prediction_acc)
      est_pop_mm <- update_pop(
        update_data = as.matrix(update_data),
        est_pop = est_pop,
        n_nodes = n_nodes
      )
      offset_pop_mm <- est_pop_mm[data$from] + est_pop_mm[data$to]
      prediction_mm <- exp(data$offset + offset_pop_mm + offset_nonpop)
      llh_mm <- eval_llh_pois(outcome = data$event, mean = prediction_mm)
      if (llh_acc > llh_mm) {
        est_pop <- est_pop_acc
      } else {
        est_pop <- est_pop_mm
      }
    }
    else {
      est_pop <- update_pop(
        update_data = as.matrix(update_data),
        est_pop = est_pop,
        n_nodes = n_nodes
      )
    }
    offset_pop <- est_pop[data$from] + est_pop[data$to]

    if (sum(is.nan(est_pop)) > 0) {
      browser()
      data$prediction_nonpop * exp(offset_pop)
    }
    est_pop_hist[it, ] <- est_pop
    prediction <- exp(data$offset + offset_pop + offset_nonpop)
    ind_issue <- which(is.infinite(prediction))
    if (length(ind_issue) > 0) {
      # cat("Infinite predictions\n")
      prediction[ind_issue] <- max(prediction[-ind_issue])
    }

    llh_hist[it] <- eval_llh_pois(outcome = data$event, mean = prediction)
    if (verbose) {
      cat("Likelihood ", round(llh_hist[it], 3), "\n")
    }

    if (it > 1) {
      part_1 <- sqrt(sum((
        est_pop_hist[it, ] - est_pop_hist[it - 1, ]
      )^2) +
        sum((
          est_nonpop_hist[it, ] - est_nonpop_hist[it - 1, ]
        )^2))
      # Rel likelihood changes
      part_2 <- abs(llh_hist[it] - llh_hist[it - 1]) / abs(llh_hist[it])
      val <- max(part_1,part_2)
      if (verbose) {
        cat("Convergence criterion ", round(val, 3), "\n")
      }

      if (val < tol) {
        if (verbose) {
          cat("Converged after", it, "iterations\n")
        }

        break
      }
    }


    # update_cpp <- Sys.time() -now
  }
  data_tmp <- cbind(data$from,
                    data$to,
                    exp(data$offset + offset_nonpop + offset_pop),
                    covarites)
  information <- get_A_B_C_exact(data_tmp, n_nodes = n_nodes)
  which_identifiable_pop <- diag(information$A) != 0
  information$B <- information$B[which_identifiable_pop, ]

  A_inv <- tryCatch({
    solve(information$A[which_identifiable_pop, which_identifiable_pop])
  }, error = function(e) {
    return(MASS::ginv(information$A[which_identifiable_pop, which_identifiable_pop]))
  })
  # A_inv <- solve(information$A[which_identifiable_pop,which_identifiable_pop])
  # A_inv <- diag(1/diag(information$A[which_identifiable_pop,which_identifiable_pop]))
  fisher_info <- information$C - t(information$B) %*% A_inv %*% information$B
  fisher_info_identifiable <- fisher_info[identifiable, identifiable]
  covariance_non_identifiable <- solve(fisher_info_identifiable)
  covariance_non <- matrix(NA,
                           ncol = nrow(fisher_info),
                           nrow = nrow(fisher_info))
  covariance_non[identifiable, identifiable] <- covariance_non_identifiable
  est_nonpop[!identifiable] <- NA
  est_nonpop_hist[, !identifiable] <- NA

  est_pop <- as.vector(est_pop)
  names(est_pop) <- est_pop_names
  colnames(est_pop_hist) <- est_pop_names
  names(est_nonpop) <- est_nonpop_names
  colnames(est_nonpop_hist) <- est_nonpop_names
  llh = calc_llh_scaled(pred = prediction,
                                     delta = data$event,
                                     pair_id =  data$pair_id)
  res <- list(
    est_pop = est_pop,
    est_pop_hist = est_pop_hist[1:it, ],
    est_nonpop = est_nonpop,
    est_nonpop_hist = est_nonpop_hist[1:it, ],
    covariance_nonpop = covariance_non,
    llh = llh,
    llh_hist = llh_hist[1:it]-(llh_hist[it] - llh)
  )
  class(res) <- "dem.mm"
  return(res)
}


update_nonpop <- function(data,
                          covarites,
                          prediction,
                          est_nonpop,
                          identifiable) {
  ind_issue <- which(is.infinite(prediction))
  if (length(ind_issue) > 0) {
    # cat("Infinite predictions\n")
    prediction[ind_issue] <- max(prediction[-ind_issue])
  }
  tmp_mat <- sweep(t(covarites[, identifiable]), 2, prediction, "*")
  tmp_mat_inv <- tryCatch({
    solve(tmp_mat %*% covarites[, identifiable])
  }, error = function(e) {
    return(MASS::ginv(tmp_mat %*% covarites[, identifiable]))
  })
  est_nonpop[identifiable] <- est_nonpop[identifiable] +
    tmp_mat_inv %*% tmp_mat %*% ((data$event - prediction) / prediction)
  return(est_nonpop)
}

update_single_actor_MM <- function(actor, update_data, est_pop) {
  tmp_data <- update_data[c(find_to(actor, F, n_nodes) + 1, find_from(actor, F, n_nodes) + 1), ]
  other <- tmp_data[, 1] + tmp_data[, 2] - actor
  res <- log(1e-08 + sqrt(exp(est_pop[actor]) * sum(tmp_data[, 3]) /
                            (1e-08 + sum(
                              tmp_data[, 4] * exp(est_pop[other])
                            ))))
  if (is.na(res)) {
    browser()
  }
  if (!is.finite(res)) {
    browser()
  }
  return(res)
}

#' Validate the Structure of a Dyadic Interaction Matrix
#'
#' This function checks the validity of a dyadic interaction matrix by ensuring
#' that each interaction start event has a corresponding end event, that no
#' interactions overlap within a dyad, and that no missing values are present.
#'
#' @param df A data frame with at least four columns, representing events, where:
#' \describe{
#'   \item{Column 1}{Event timing or ID (e.g., timestamp).}
#'   \item{Column 2}{"From" node ID for the dyadic interaction.}
#'   \item{Column 3}{"To" node ID for the dyadic interaction.}
#'   \item{Column 4}{Event type (1 for start, 0 for end of interaction).}
#' }
#'
#' @return Logical; \code{TRUE} if all interactions are valid, \code{FALSE} otherwise.
#' If the data contains missing values, the function issues a warning and returns \code{FALSE}.
#'
#' @details
#' The function performs the following checks:
#' \itemize{
#'   \item Missing values: If any are found, a warning is issued and \code{FALSE} is returned.
#'   \item Interaction pairing: Each start event (1) must have a corresponding end event (0) without overlap.
#'   \item Non-overlapping intervals: Ensures that no start event occurs while another interaction is active.
#' }
#'
#' @examples
#' # Assuming `df` is a properly formatted data frame with dyadic events
#' is_valid <- check_matrix(df)
#'
#' @export
check_matrix <- function(df) {
  df <- df[order(df[, 2], df[, 3], df[, 1]), ]

  if (sum(is.na(df)) > 0) {
    warning("Found missing values in the data.")
    return(FALSE)
  }

  # Get the unique pairs of 'from' and 'to'
  unique_dyads <- unique(df[, 2:3])

  for (dyad in 1:nrow(unique_dyads)) {
    # cat(dyad,"\n")
    # if(dyad==41){
    #   browser()
    # }
    # Subset the matrix for the current dyad
    dyad_data <- matrix(df[df[, 2] == unique_dyads[dyad, 1] &
                             df[, 3] == unique_dyads[dyad, 2], ], ncol = 4)

    # Initialize variables to track the current interval
    open_interaction <- FALSE  # Track if there's an ongoing interaction
    for (i in 1:nrow(dyad_data)) {
      event_type <- dyad_data[i, 4]  # Access the type (start or end)

      if (event_type == 1) {
        # Start of an interaction
        if (open_interaction) {
          # If there's already an open interaction, this "start" would overlap
          return(FALSE)  # Overlap found, return FALSE
        } else {
          # Mark the interaction as open
          open_interaction <- TRUE
        }
      } else if (event_type == 0) {
        # End of an interaction
        if (!open_interaction) {
          warning("Found an end event without a corresponding start event.")
          return(FALSE)  # Invalid interaction sequence, return FALSE
        } else {
          # Close the open interaction
          open_interaction <- FALSE
        }
      }
    }

    # After processing all events for this dyad, check if there's any unclosed interaction
    if (open_interaction) {
      return(FALSE)  # Unclosed interaction found, return FALSE
    }
  }
  return(TRUE)
}

#' @method plot dem.mm
#' @export
plot.dem.mm <- function(x, ..., coefs = TRUE, popularity = TRUE,
                        time = TRUE) {
  # Plot the llh per iteration
  plot(x$llh_hist, type = "l", xlab = "Iteration", ylab = "Log-likelihood")
  if(coefs){
    # Plot the sparsity estimates per iteration
    plot(NA, xlim=c(1,nrow(x$est_nonpop_hist)),
         ylim=range(range(x$est_nonpop_hist)),
         xlab="Iteration", ylab="Estimates")

    for (tmp in 1:ncol(x$est_nonpop_hist)){
      lines(y = x$est_nonpop_hist[,tmp], x = 1:nrow(x$est_nonpop_hist), col = tmp)
    }
  }

  if(popularity){
    # Plot the sparsity estimates per iteration
    plot(NA, xlim=c(1,nrow(x$est_pop_hist)),
         ylim=range(range(x$est_pop_hist)),
         xlab="Iteration", ylab="Popularity Estimates")

    for (tmp in 1:ncol(x$est_pop_hist)){
      lines(y = x$est_pop_hist[,tmp], x = 1:nrow(x$est_pop_hist), col = tmp)
    }
  }
  if(time){
    # Plot the sparsity estimates per iteration
    plot(NA, xlim=c(1,nrow(x$est_time_hist)),
         ylim=range(range(x$est_time_hist)),
         xlab="Iteration", ylab="Temporal Estimates")

    for (tmp in 1:ncol(x$est_time_hist)){
      lines(y = x$est_time_hist[,tmp], x = 1:nrow(x$est_time_hist), col = tmp)
    }
  }

}

