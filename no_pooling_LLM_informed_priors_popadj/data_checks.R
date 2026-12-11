# Verification of the data step, sourced by the main script right after it (before any model runs).
# Needs df_model (Pop_U5, Pop_U5_ref, SAM_raw, rate, P, SAM), pop_u5_ref, pop_ref, SAM_BURDEN_FACTOR. Stops if a check fails.
local({
  cat("\n================ DATA CHECKS (pop_ref =", pop_ref, ") ================\n")
  fails <- character(0)
  check <- function(label, got, want, tol) {
    ok <- length(got) == length(want) && all(abs(got - want) <= tol)
    cat(sprintf("%s %s\n   got:      %s\n   expected: %s\n", if (ok) "PASS" else "FAIL", label,
                paste(format(got, big.mark = ",", trim = TRUE), collapse = "; "), paste(format(want, big.mark = ",", trim = TRUE), collapse = "; ")))
    if (!ok) fails <<- c(fails, label)
  }
  obs <- !is.na(df_model$rate)
  check("observed rows", sum(obs), 663, 0)
  check("mean of r_dt over observed rows", round(mean(df_model$rate[obs]), 4), 0.0247, 0.00005)
  check("sum of U_ref over districts", round(sum(pop_u5_ref)), if (pop_ref == "jul2021") 3147435 else 2465505, 1)
  nat <- df_model[obs, ] %>% group_by(Year, Month) %>% summarise(P = sum(P), burden_file = sum(SAM_raw), .groups = "drop")
  bw  <- df_model[df_model$District == "Belet Weyne", ]; bw <- bw[order(bw$Year, bw$Month), ]
  if (pop_ref == "jul2021") {
    check("national sum of P_dt by round (observed rows)", round(nat$P),
          c(106812, 59488, 86257, 68281, 88170, 82740, 72874, 73292, 82092), 1)
    check("conventional benchmark Jul 2021 = 2.6 * sum(P) = FSNAU burden", round(SAM_BURDEN_FACTOR * nat$P[9]), 213440, 1)
    check("Belet Weyne P_dt", round(bw$P), c(1842, 835, 2020, 1446, 3024, 1889, 1456, 886, 1162), 1)
    check("Belet Weyne U_ref", round(bw$Pop_U5_ref[1]), 57552, 1)
  } else {
    cat("(the national / Belet Weyne / benchmark targets are defined for jul2021 only)\n")
    cat("national sum of P_dt by round:", paste(format(round(nat$P), big.mark = ",", trim = TRUE), collapse = "; "), "\n")
  }
  # internal consistency: the rate is the same whatever population it is multiplied by
  check("max |P / U_ref - SAM_file / (2.6 * U5)|", max(abs(df_model$P[obs] / df_model$Pop_U5_ref[obs] - df_model$SAM_raw[obs] / (2.6 * df_model$Pop_U5[obs]))), 0, 1e-12)
  check("model input column SAM equals P", max(abs(df_model$SAM - df_model$P)), 0, 0)
  fill_want <- ave(df_model$rate, df_model$District, FUN = function(v) mean(v, na.rm = TRUE))
  check("filled-in rows use the district's mean observed rate", max(abs(df_model$P[!obs] / df_model$Pop_U5_ref[!obs] - fill_want[!obs])), 0, 1e-12)
  cat("\nfilled-in rows (no population, so no rate):\n")
  print(as.data.frame(df_model[!obs, c("District", "Year", "Month", "SAM_raw", "rate_used", "P")]))
  if (length(fails)) stop("DATA CHECKS FAILED: ", paste(fails, collapse = " | "))
  cat("================ ALL CHECKS PASSED ================\n\n")
})
