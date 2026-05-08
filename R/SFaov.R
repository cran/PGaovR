#' One-Factor ANOVA for Agricultural Designs
#'
#' Performs analysis of variance for one-factor experiments under
#' Completely Randomized Design (CRD), Randomized Block Design (RBD),
#' and Latin Square Design (LSD). Supports multiple response variables,
#' data transformation, and mean comparison tests.
#'
#' @param data A data frame containing experimental data.
#' @param design Type of design. One of "CRD", "RBD", or "LSD".
#' @param treatment Name of treatment column in the dataset.
#' @param replication Name of replication/block column (required for RBD).
#' @param row Name of row factor (required for LSD).
#' @param column Name of column factor (required for LSD).
#' @param responsevar Specific variables c("v1" ,"v2", "v3") or "all".
#' @param test Mean comparison test. Options include "lsd", "tukey", or "duncan".
#' @param transform List specifying transformations for variables.
#' Options include "log", "sqrt", and "arcsine".
#' @param narc Numeric or list specifying denominator for arcsine transformation.
#' @param alpha Significance level (e.g., 0.05).
#'
#' @details
#' This function supports:
#' \itemize{
#'   \item Analysis for CRD, RBD, and LSD designs
#'   \item Multiple response variables
#'   \item Data transformations (log, square root, arcsine)
#'   \item Mean separation tests (LSD, Tukey, Duncan)
#'   \item Combined summary table output
#' }
#'
#' @return A list containing:
#' \describe{
#'   \item{Individual outputs}{
#'     Analysis results for each response variable separately.
#'   }
#'   \item{Summary statistics}{
#'     Arithmetic mean, standard deviation, minimum, and maximum values for each variable.
#'   }
#'   \item{Shapiro-Wilk test}{
#'     Results of the Shapiro-Wilk test for normality.
#'   }
#'   \item{ANOVA and mean comparison}{
#'     ANOVA table along with mean comparison based on the selected test for each response variable.
#'   }
#'   \item{Combined table}{
#'     A summary table including mean +- SD, grouping letters, SEm, SEd, CD, and CV values for all variables.
#'   }
#' }
#'
#' @importFrom stats anova as.formula ave sd setNames
#' @importFrom stats aov reformulate pf qt qtukey shapiro.test na.omit
#' @importFrom multcompView multcompLetters
#' @importFrom utils combn as.roman
#'
#' @examples
#'
#' # Example
#' data(Gnutdataset)
#' head(Gnutdataset)
#'
#' #Analysis for CRD / one way anova
#' Out_crd <- aov_of(Gnutdataset,
#'            design = "CRD",
#'            treatment = "Trt",
#'            responsevar =c ("Germ", "Plntht",	"Nopodplnt"	,"Wt"),    # only selected variables
#'            alpha = 0.05 )
#'
#'Out_crd$Germ
#'
#'Out_crd$Combined_table
#'
#'#Analysis for RBD / two way anova
#'Out_rbd <- aov_of(Gnutdataset,
#'            design = "RBD",
#'            treatment = "Trt",
#'            replication = "Rep",
#'            responsevar = "all",
#'            transform = list(Noflwr="sqrt", Germ="arcsine", Disease="arcsine"),
#'            narc = list(Germ=10, Disease=5),
#'            alpha = 0.05 )
#'
#' # Single variable result
#' Out_rbd$Germ
#'
#' # Combined table for all varaibles
#' Out_rbd$Combined_table
#'
#' # Entire output
#'Out_rbd
#'
#' #Example without transformation
#' Out_rbd2 <- aov_of( Soildataset,
#'   design = "RBD",
#'   treatment = "TRT",
#'   replication = "REP",
#'   responsevar = "all",
#'   test = "lsd",
#'   alpha = 0.05 )
#'
#' Out_rbd2$Combined_table

#' @export
aov_of <-  function(data,
                    design = c("CRD", "RBD", "LSD"),
                    treatment,
                    replication = NULL,
                    row = NULL,
                    column = NULL,
                    responsevar = "all",
                    test = c("lsd", "tukey", "duncan"),
                    transform = NULL,
                    narc = 1,
                    alpha = 0.05) {

  design <- match.arg(design)
  test   <- match.arg(test)

  if (!requireNamespace("multcompView", quietly = TRUE)) {
    stop("Package 'multcompView' required")
  }

  fmt <- function(x) format(round(x, 2), nsmall = 2)

  #Select response variables
  if (identical(responsevar, "all") || responsevar[1] == "all") {
    responses <- names(data)[sapply(data, is.numeric)]
  } else {
    responses <- responsevar
  }

  # Make sure requested variables exist and are numeric
  missing_vars <- setdiff(responses, names(data))
  if (length(missing_vars) > 0) {
    stop("Variables not found in data: ", paste(missing_vars, collapse = ", "))
  }
  non_num <- names(which(!sapply(data[responses], is.numeric)))
  if (length(non_num) > 0) {
    stop("Variables are not numeric: ", paste(non_num, collapse = ", "))
  }

  # Prepare transform_list
  transform_list <- setNames(rep(list(NULL), length(responses)), responses)

  if (!is.null(transform)) {
    if (is.character(transform) && length(transform) == 1) {
      transform_list[] <- transform
    } else if (is.list(transform)) {
      if (is.null(names(transform)) || any(names(transform) == "")) {
        stop("'transform' list must have valid variable names", call. = FALSE)
      }
      known <- intersect(names(transform), responses)
      for (v in known) {
        val <- transform[[v]]
        if (!is.character(val) || length(val) != 1 || !nzchar(val)) {
          stop("Invalid transformation for '", v)
        }
        transform_list[[v]] <- val
      }
      unknown <- setdiff(names(transform), responses)
      if (length(unknown) > 0) {
        warning("Transform specified for non-analyzed variables: ",
                paste(unknown, collapse = ", "))
      }
    } else {
      stop("'transform' must be NULL, single string, or named list")
    }
  }

  # Prepare narc_list
  default_narc <- 1L

  if (is.list(narc)) {
    if (is.null(names(narc)) || any(names(narc) == "")) {
      stop("'narc' list must have valid variable names")
    }
    narc_list <- setNames(rep(list(default_narc), length(responses)), responses)
    for (v in intersect(names(narc), responses)) {
      val <- narc[[v]]
      if (!is.numeric(val) || length(val) != 1 || val != floor(val) || val < 1) {
        stop("Invalid narc for ", v)
      }
      narc_list[[v]] <- as.integer(val)
    }
  } else if (is.numeric(narc) && length(narc) == 1 && narc >= 1) {
    narc_list <- setNames(rep(list(as.integer(narc)), length(responses)), responses)
  } else {
    stop("'narc' must be single positive integer or named list")
  }

  # Main loop
  results_all <- list()
  combined_trait_table <- list()

  for (resp in responses) {

    y_original <- data[[resp]]
    y <- y_original
    transformed <- FALSE

    this_trans <- transform_list[[resp]]
    this_narc  <- narc_list[[resp]]

    #Apply transformation
    if (!is.null(this_trans)) {

      if (this_trans == "log") {
        y <- log(y_original + if (any(y_original == 0, na.rm = TRUE)) 0.5 else 0)
      } else if (this_trans == "sqrt") {
        y <- sqrt(y_original + if (any(y_original == 0, na.rm = TRUE)) 0.5 else 0)
      } else if (this_trans == "arcsine") {

        if (any(y_original > 100, na.rm = TRUE)) {
          warning("The arcsine transformation is applicable when observations are
                  expressed as percentages between 0 and 100")
        }

        y2 <- y_original
        adj <- 1 / (4 * this_narc)
        y2[y2 == 0]   <- adj
        y2[y2 == 100] <- 100 - adj
        y <- asin(sqrt(y2 / 100)) * 180 / pi

      } else {
        stop("Unsupported transformation for ", resp)
      }

      transformed <- TRUE
    }

    data_temp <- data
    data_temp$Ytemp <- y

    # Summary statistics
    summary_table <- data.frame(
      Data = "Original",
      Mean = round(mean(y_original, na.rm = TRUE), 4),
      SD   = round(sd(y_original, na.rm = TRUE), 4),
      Min  = round(min(y_original, na.rm = TRUE), 4),
      Max  = round(max(y_original, na.rm = TRUE), 4)
    )

    if (transformed) {
      summary_table <- rbind(summary_table,
                             data.frame(
                               Data = "Transformed",
                               Mean = round(mean(y, na.rm = TRUE), 4),
                               SD   = round(sd(y, na.rm = TRUE), 4),
                               Min  = round(min(y, na.rm = TRUE), 4),
                               Max  = round(max(y, na.rm = TRUE), 4)
                             ))
    }

    # Normality
    sh1 <- shapiro.test(y_original)
    normalitytest <- data.frame(
      Data="Original",
      W=round(sh1$statistic,4),
      P_value=round(sh1$p.value,4),
      Normal=ifelse(sh1$p.value>alpha,"YES","NO")
    )

    if (transformed) {
      sh2 <- shapiro.test(y)
      normalitytest <- rbind(normalitytest,
                             data.frame(Data="Transformed",
                                        W=round(sh2$statistic,4),
                                        P_value=round(sh2$p.value,4),
                                        Normal=ifelse(sh2$p.value>alpha,"YES","NO")))
    }

    # Model
    if (design == "CRD") form <- as.formula(paste("Ytemp ~", treatment))
    if (design == "RBD") form <- as.formula(paste("Ytemp ~", replication, "+", treatment))
    if (design == "LSD") form <- as.formula(paste("Ytemp ~", row, "+", column, "+", treatment))

    model <- aov(form, data = data_temp)
    anovtab <- anova(model)
    anovtable <- summary(model)

    MSerror  <- anovtab["Residuals", "Mean Sq"]
    df_error <- anovtab["Residuals", "Df"]

    r <- mean(table(data[[treatment]]))

    # Means
    grp <- data[[treatment]]
    means_orig <- tapply(y_original, grp, mean)
    sd_orig    <- tapply(y_original, grp, sd)
    means_trans <- tapply(y, grp, mean)
    sd_trans    <- tapply(y, grp, sd)

    # Stats
    SEm <- sqrt(MSerror / r)
    SEd <- sqrt(2 * MSerror / r)
    CD  <- qt(1 - alpha/2, df_error) * SEd
    HSD <- qtukey(1 - alpha, length(means_trans), df_error) * sqrt(MSerror / r)
    CV  <- (sqrt(MSerror) / mean(y_original)) * 100

    # p-value safe extraction
    p_treatment <- anovtab[which(rownames(anovtab)==treatment),"Pr(>F)"]

    if (p_treatment > alpha) {
      letters_grp <- rep("", length(means_orig))
      crit_val <- "NS"
    } else {

      ord <- order(means_trans, decreasing = TRUE)
      m_sorted <- means_trans[ord]
      n_sorted <- names(m_sorted)

      diffmat <- abs(outer(m_sorted, m_sorted, `-`))
      sig <- matrix(FALSE, length(m_sorted), length(m_sorted))

      t_len <- length(m_sorted)

      if (test == "lsd") sig <- diffmat > CD
      if (test == "tukey") sig <- diffmat > HSD

      if (test == "duncan") {
        R <- numeric(t_len)
        for (k in 2:t_len) {
          qv <- qtukey(1 - alpha, k, df_error) / sqrt(2)
          R[k] <- qv * sqrt(MSerror / r)
        }

        for (i in 1:(t_len-1)) {
          for (j in (i+1):t_len) {
            if (diffmat[i,j] >= R[j-i+1]) sig[i,j] <- TRUE
          }
        }
        sig <- sig | t(sig)
      }

      diag(sig) <- FALSE

      pairs <- sig[lower.tri(sig)]
      names(pairs) <- combn(n_sorted, 2, paste, collapse = "-")

      let <- multcompView::multcompLetters(pairs)$Letters
      letters_grp <- let[match(names(means_trans), names(let))]
      letters_grp[is.na(letters_grp)] <- ""

      crit_val <- if (test == "lsd") fmt(CD) else if (test == "tukey") fmt(HSD) else " "
    }

    #outmeantab
    if (transformed) {
      numeric_df <- data.frame(Level = names(means_orig), AVG = fmt(means_orig), STD = fmt(sd_orig),
                               AVGt = fmt(means_trans), STDt = fmt(sd_trans), Ltr = letters_grp,
                               stringsAsFactors = FALSE, row.names = NULL)
    } else {
      numeric_df <- data.frame(Level = names(means_orig), AAVG = fmt(means_orig), STD = fmt(sd_orig),
                               Ltr = letters_grp, stringsAsFactors = FALSE, row.names = NULL)
    }

    # Output table
    if (transformed) {
      values <- paste0(fmt(means_orig), " +- ", fmt(sd_orig),
                       " (", fmt(means_trans), " +- ", fmt(sd_trans), ") ",
                       letters_grp)
    } else {
      values <- paste0(fmt(means_orig), " +- ", fmt(sd_orig), " ", letters_grp)
    }

    out <- data.frame(Level = names(means_orig), Value = values)
    names(out)[2] <- resp

    stat_rows <- data.frame(
      Level = c("SEm +-", "SEd +-",
                if (test=="lsd") "CD(0.05)" else if (test=="tukey") "HSD" else " ",
                "CV%"),
      Value = c(fmt(SEm), fmt(SEd), crit_val, fmt(CV))
    )
    names(stat_rows)[2] <- resp

    final_table <- rbind(out, stat_rows)

    results_all[[resp]] <- list(
      Summarydata  = summary_table,
      Normality    = normalitytest,
      ANOVA        = anovtable,
      Means_table  = final_table, outA=numeric_df
    )

    combined_trait_table[[resp]] <- final_table[,2,drop=FALSE]
    rownames(combined_trait_table[[resp]]) <- final_table$Level
  }

  combined_df <- do.call(cbind, combined_trait_table)
  combined_df <- data.frame(Level = rownames(combined_df), combined_df, row.names = NULL)

  results_all$Combined_table <- combined_df

  return(results_all)
}
