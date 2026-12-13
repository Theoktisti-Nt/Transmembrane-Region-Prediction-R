
# 1. Hydrophobicity scale from the course material

hydrophobicity <- c(
  A = 0.616,
  C = 0.680,
  D = 0.028,
  E = 0.043,
  F = 1.000,
  G = 0.501,
  H = 0.165,
  I = 0.943,
  K = 0.283,
  L = 0.943,
  M = 0.738,
  N = 0.236,
  P = 0.711,
  Q = 0.251,
  R = 0.000,
  S = 0.359,
  T = 0.450,
  V = 0.825,
  W = 0.878,
  Y = 0.880
)

amino_names <- c(
  "Alanine", "Cysteine", "Aspartate", "Glutamate",
  "Phenylalanine", "Glycine", "Histidine", "Isoleucine",
  "Lysine", "Leucine", "Methionine", "Asparagine",
  "Proline", "Glutamine", "Arginine", "Serine",
  "Threonine", "Valine", "Tryptophan", "Tyrosine"
)

hydrophobicity_table <- data.frame(
  Symbol = names(hydrophobicity),
  Amino_Acid = amino_names,
  Hydrophobicity = unname(hydrophobicity)
)

# Display values horizontally in blocks of ten amino acids.
print_horizontal <- function(data, block_size = 10) {
  for (first in seq(1, nrow(data), by = block_size)) {
    last <- min(first + block_size - 1, nrow(data))
    idx <- first:last
    cat("\n")
    for (column in names(data)) {
      values <- data[[column]][idx]
      if (column == "Hydrophobicity") {
        values <- sprintf("%.3f", values)
      }
      cat(sprintf("%-16s", column),
          paste(sprintf("%6s", as.character(values)), collapse = ""),
          "\n", sep = "")
    }
  }
}

print_horizontal(hydrophobicity_table[, setdiff(names(hydrophobicity_table), "Amino_Acid"), drop = FALSE])


# 2. Analysis parameters
# A sliding window of 19 amino acids was selected based on
# Kyte and Doolittle (1982).
# Reference: A simple method for displaying the
# hydropathic character of a protein.
# https://doi.org/10.1016/0022-2836(82)90515-0

# The hydrophobicity values are taken from the course
# material (hydrophobicity.txt).
# Thresholds are exploratory and were selected for
# comparison, not as validated biological cutoffs.

window_size <- 19
step <- 1
thresholds <- c(0.50, 0.60, 0.65, 0.75)
selected_threshold <- 0.75

threshold_colors <- c(
  "#B8C6D9", "#AEC9BA", "#E7CDA9", "#D5A9B6"
)

analysis_parameters <- data.frame(
  Parameter = c("Window size", "Step size", "Thresholds"),
  Value = c(
    window_size,
    step,
    paste(thresholds, collapse = ", ")
  )
)

print(analysis_parameters, row.names = FALSE)


# 3. Hydrophobicity classification

get_symbols <- function(values) {

  symbols <- character(length(values))

  for (i in seq_along(values)) {

    if (values[i] <= 0.30) {
      symbols[i] <- " "

    } else if (values[i] <= 0.50) {
      symbols[i] <- "."

    } else if (values[i] <= 0.75) {
      symbols[i] <- ":"

    } else {
      symbols[i] <- "*"
    }
  }

  symbols
}

hydrophobicity_table$Category <- get_symbols(
  hydrophobicity_table$Hydrophobicity
)

# Display the amino acid sequence and its symbols on two aligned lines.
print_symbol_profile <- function(amino_acids, symbols, block_size = 60) {
  for (first in seq(1, length(amino_acids), by = block_size)) {
    last <- min(first + block_size - 1, length(amino_acids))
    positions <- first:last
    cat(paste(amino_acids[positions], collapse = ""), "\n", sep = "")
    cat(paste(symbols[positions], collapse = ""), "\n\n", sep = "")
  }
}

print_symbol_profile(hydrophobicity_table$Symbol,
                     hydrophobicity_table$Category)
cat("\nSymbol legend: blank <= 0.30; . > 0.30 to 0.50; : > 0.50 to 0.75; * > 0.75\n")


# 4. Protein sequence validation

get_hydrophobicity <- function(sequence) {

  sequence <- toupper(sequence)
  sequence <- gsub("[[:space:]]", "", sequence)

  amino_acids <- strsplit(sequence, "")[[1]]

  invalid <- setdiff(
    amino_acids,
    names(hydrophobicity)
  )

  if (length(invalid) > 0) {

    stop(paste(
      "Invalid amino acid symbols:",
      paste(invalid, collapse = ", ")
    ))
  }

  if (length(amino_acids) < window_size) {

    stop("At least 19 amino acids are required.")
  }

  values <- unname(hydrophobicity[amino_acids])

  data.frame(
    Position = seq_along(amino_acids),
    Amino_Acid = amino_acids,
    Hydrophobicity = values,
    Symbol = get_symbols(values)
  )
}


# 5. Sliding window analysis
# Each window contains 19 consecutive amino acids.
# The window moves one position at a time (step = 1).
# Calculate the mean hydrophobicity of each window.
# Retain all overlapping windows (1-19, 2-20, 3-21, etc.).

calculate_windows <- function(amino_data) {

  n <- nrow(amino_data)

  starts <- seq(
    1,
    n - window_size + 1,
    by = step
  )

  windows <- data.frame(
    Window = seq_along(starts),
    Start = starts,
    End = starts + window_size - 1,
    Center = starts + (window_size - 1) / 2,
    Sequence = character(length(starts)),
    Mean_Hydrophobicity = numeric(length(starts))
  )

  for (i in seq_along(starts)) {

    positions <- windows$Start[i]:windows$End[i]

    windows$Sequence[i] <- paste(
      amino_data$Amino_Acid[positions],
      collapse = ""
    )

    windows$Mean_Hydrophobicity[i] <- mean(
      amino_data$Hydrophobicity[positions]
    )
  }

  windows
}


# 6. Threshold comparison

get_positive_windows <- function(windows, threshold) {

  windows[
    windows$Mean_Hydrophobicity > threshold,
    ,
    drop = FALSE
  ]
}

summarize_thresholds <- function(windows) {

  counts <- sapply(thresholds, function(t) {

    sum(windows$Mean_Hydrophobicity > t)
  })

  data.frame(
    Threshold = thresholds,
    Total_Windows = nrow(windows),
    Positive_Windows = counts,
    Percentage = round(
      counts / nrow(windows) * 100,
      2
    )
  )
}


# 7. Group consecutive positive windows
# Retain all original overlapping windows.

summarize_regions <- function(windows, threshold) {

  positive <- get_positive_windows(
    windows, threshold
  )

  regions <- data.frame(
    Region = integer(),
    Start = integer(),
    End = integer(),
    Number_of_Windows = integer(),
    Best_Window_Start = integer(),
    Best_Window_End = integer(),
    Maximum_Mean = numeric()
  )

  if (nrow(positive) == 0) {

    return(regions)
  }

  groups <- cumsum(
    c(TRUE, diff(positive$Start) > step)
  )

  for (g in unique(groups)) {

    selected <- positive[
      groups == g,
      ,
      drop = FALSE
    ]

    best <- which.max(
      selected$Mean_Hydrophobicity
    )

    regions <- rbind(
      regions,
      data.frame(
        Region = g,
        Start = min(selected$Start),
        End = max(selected$End),
        Number_of_Windows = nrow(selected),
        Best_Window_Start = selected$Start[best],
        Best_Window_End = selected$End[best],
        Maximum_Mean = selected$Mean_Hydrophobicity[best]
      )
    )
  }

  regions
}


# 8. Visualization

# Hydrophobicity profile and candidate window positions.

plot_profile <- function(windows,
                         protein_length,
                         protein_name) {

  positive <- get_positive_windows(
    windows, selected_threshold
  )

  pages <- max(
    1, ceiling(nrow(positive) / 15)
  )

  for (page in seq_len(pages)) {

    dev.new(width = 10, height = 8)

    par(mfrow = c(2, 1))
    par(mar = c(4, 5, 3, 5))

    plot(
      windows$Center,
      windows$Mean_Hydrophobicity,
      type = "o",
      pch = 16,
      cex = 0.6,
      col = "#719B94",
      lwd = 2,
      xlim = c(1, protein_length),
      ylim = c(0, 1),
      xlab = "Amino acid position (window center)",
      ylab = "Mean hydrophobicity",
      main = paste(
        "Hydrophobicity Profile:", protein_name
      )
    )

    abline(
      h = thresholds,
      col = threshold_colors,
      lty = 2
    )

    legend(
      "bottomright",
      legend = sprintf("%.2f", thresholds),
      col = threshold_colors,
      lty = 2,
      bty = "n",
      cex = 0.8
    )

    if (nrow(positive) > 0) {

      rows <- seq(
        (page - 1) * 15 + 1,
        min(page * 15, nrow(positive))
      )

      selected <- positive[
        rows,
        ,
        drop = FALSE
      ]

    } else {

      selected <- positive
    }

    k <- nrow(selected)

    plot(
      NA_real_,
      NA_real_,
      xlim = c(1, protein_length),
      ylim = c(0.5, max(1, k) + 0.5),
      xlab = "Actual amino acid positions",
      ylab = "",
      yaxt = "n",
      main = paste(
        "Candidate Windows >", selected_threshold
      )
    )

    if (k == 0) {

      text(
        (protein_length + 1) / 2,
        1,
        "No candidate transmembrane windows"
      )

    } else {

      y <- rev(seq_len(k))

      rect(
        selected$Start,
        y - 0.32,
        selected$End,
        y + 0.32,
        col = "#D7E5DF",
        border = "#719B94"
      )

      axis(
        2,
        at = y,
        labels = paste(
          selected$Start,
          selected$End,
          sep = "-"
        ),
        las = 1,
        cex.axis = 0.8
      )

      axis(
        4,
        at = y,
        labels = sprintf(
          "%.4f",
          selected$Mean_Hydrophobicity
        ),
        las = 1,
        cex.axis = 0.8
      )
    }
  }
}


# Number of positive windows per threshold.

plot_thresholds <- function(summary_table, protein_name) {

  dev.new(width = 9, height = 6)

  counts <- summary_table$Positive_Windows

  positions <- barplot(
    counts,
    names.arg = sprintf("%.2f", thresholds),
    col = threshold_colors,
    ylim = c(0, max(1, counts) * 1.25),
    xlab = "Hydrophobicity threshold",
    ylab = "Number of positive windows",
    main = paste(
      "Threshold Comparison:", protein_name
    )
  )

  text(
    positions,
    counts,
    labels = counts,
    pos = 3
  )
}


# Individual amino acid values within the highest-scoring window.

plot_best_window <- function(amino_data,
                             best_window,
                             protein_name) {

  dev.new(width = 10, height = 6)

  selected <- amino_data[
    best_window$Start:best_window$End,
  ]

  barplot(
    selected$Hydrophobicity,
    names.arg = paste(
      selected$Position,
      selected$Amino_Acid,
      sep = "\n"
    ),
    col = ifelse(
      selected$Hydrophobicity > selected_threshold,
      "#E4C5A1",
      "#B5C9DE"
    ),
    ylim = c(0, 1),
    xlab = "Position and amino acid",
    ylab = "Individual hydrophobicity",
    main = paste(
      protein_name,
      "- Highest Mean Window:",
      best_window$Start,
      "-",
      best_window$End
    ),
    cex.names = 0.8
  )

  abline(
    h = selected_threshold,
    col = "#D5A9B6",
    lty = 2
  )
}


# 9. Complete protein analysis

analyze_protein <- function(sequence,
                            protein_name,
                            show_plots = TRUE,
                            show_details = TRUE) {

  amino_data <- get_hydrophobicity(sequence)

  windows <- calculate_windows(amino_data)

  summary_table <- summarize_thresholds(windows)

  positive <- get_positive_windows(
    windows, selected_threshold
  )

  regions <- summarize_regions(
    windows, selected_threshold
  )

  best <- windows[
    which.max(windows$Mean_Hydrophobicity),
    ,
    drop = FALSE
  ]

  if (show_details) {

    cat("\nProtein:", protein_name, "\n")
    cat("Amino acids:", nrow(amino_data), "\n")
    cat("Total windows:", nrow(windows), "\n")

    cat("\nHydrophobicity Classification\n")
    cat("Blank (<= 0.30), dot (> 0.30 to 0.50), colon (> 0.50 to 0.75), star (> 0.75)\n")

    print_symbol_profile(amino_data$Amino_Acid, amino_data$Symbol)

    cat("\nAll Sliding Windows\n")

    print(
      windows,
      row.names = FALSE,
      max = .Machine$integer.max
    )

    cat("\nThreshold Comparison\n")

    print(summary_table, row.names = FALSE)

    for (threshold in thresholds) {

      cat("\nCandidate Windows Above", threshold, "\n")

      selected <- get_positive_windows(
        windows, threshold
      )

      if (nrow(selected) == 0) {

        cat("No candidate windows detected.\n")

      } else {

        print(
          selected,
          row.names = FALSE,
          max = .Machine$integer.max
        )
      }
    }

    cat(
      "\nCandidate Regions Above",
      selected_threshold,
      "\n"
    )

    if (nrow(regions) == 0) {

      cat("No candidate transmembrane regions detected.\n")

    } else {

      print(regions, row.names = FALSE)

      cat("\nHighest-Scoring Candidate Window\n")

      print(best, row.names = FALSE)
    }
  }

  if (show_plots) {

    plot_profile(
      windows,
      nrow(amino_data),
      protein_name
    )

    plot_thresholds(
      summary_table,
      protein_name
    )

    if (nrow(positive) > 0) {

      plot_best_window(
        amino_data,
        best,
        protein_name
      )
    }
  }

  invisible(list(
    Amino_Acids = amino_data,
    Windows = windows,
    Summary = summary_table,
    Positive_Windows = positive,
    Candidate_Regions = regions,
    Best_Window = best
  ))
}


# 10. Test 1: Detection of one hydrophobic region

sequence_1 <- "DEKRQSTLLVIFWLLVIFWLLVIFKDEQRS"

cat("\nTest 1: Detection of one hydrophobic region\n")
cat("Input sequence:", sequence_1, "\n")
cat("Expected result: One candidate region.\n")

test_1 <- analyze_protein(
  sequence_1,
  "Test 1"
)


# 11. Test 2: Absence of hydrophobic regions

sequence_2 <- "DEKRQSTNDEKRQSTNDEKRQSTNDEKRQS"

cat("\nTest 2: Absence of hydrophobic regions\n")
cat("Input sequence:", sequence_2, "\n")
cat("Expected result: No candidate regions.\n")

test_2 <- analyze_protein(
  sequence_2,
  "Test 2"
)


# 12. Test 3: Detection of two hydrophobic regions

sequence_3 <- paste0(
  "DEKRQSTNDE",
  "LLVIFWLLVIFWLLVIFWL",
  "DEKRQSTNDEKRQSTNDEKR",
  "VILFWLVILFWLVILFWLV",
  "DEKRQSTNDE"
)

cat("\nTest 3: Detection of two hydrophobic regions\n")
cat("Input sequence:", sequence_3, "\n")
cat("Expected result: Two candidate regions.\n")

test_3 <- analyze_protein(
  sequence_3,
  "Test 3"
)


# 13. User-defined protein sequences

cat("\nAccepted amino acid symbols:\n")
cat("A C D E F G H I K L M N P Q R S T V W Y\n")

print_horizontal(hydrophobicity_table[, setdiff(names(hydrophobicity_table), "Amino_Acid"), drop = FALSE])

cat("\nMinimum sequence length: 19 amino acids.\n")
cat("Longer sequences are accepted.\n")
cat("Amino acids may appear more than once.\n")
cat("Uppercase and lowercase letters are accepted.\n")
cat("Numbers and unsupported symbols are not accepted.\n")

# Replace the example sequence below to experiment with the algorithm.
# Alternatively, enter your own sequences directly in Section 15
# without modifying the code.

user_sequences <- c(
  "MLVIFWLLVIFWLLVIFWLDEKRQST"
)

user_results <- list()

for (i in seq_along(user_sequences)) {

  protein_name <- paste("User Protein", i)

  result <- tryCatch(

    analyze_protein(
      user_sequences[i],
      protein_name
    ),

    error = function(e) {

      cat(conditionMessage(e), "\n")
      NULL
    }
  )

  user_results[i] <- list(result)
}


# 14. Extra case study: Human PD-L1 (UniProt Q9NZQ7)

pdl1_sequence <- paste0(
  "MRIFAVFIFMTYWHLLNAFTVTVPKDLYVVEYGSNMTIEC",
  "KFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS",
  "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGG",
  "ADYKRITVKVNAPYNKINQRILVVDPVTSEHELTCQAEGY",
  "PKAEVIWTSSDHQVLSGKTTTTNSKREEKLFNVTSTLRIN",
  "TTTNEIFYCTFRRLDPEENHTAELVIPELPLAHPPNERTH",
  "LVILGAILLCLGVALTFIFRLRKGRMMDVKKCGIQDTNSK",
  "KQSDTHLEET"
)

# Apply the same algorithm and extract the highest-scoring window.
pdl1 <- analyze_protein(pdl1_sequence, "PD-L1",
                        show_plots = FALSE, show_details = FALSE)
best <- pdl1$Best_Window

# Compare the highest-scoring window with the UniProt transmembrane
# annotation (positions 239-259, based on sequence analysis).
reference <- 239:259
prediction <- best$Start:best$End
common <- intersect(reference, prediction)
coverage <- round(100 * length(common) / length(reference), 2)
overlap <- round(100 * length(common) / length(prediction), 2)

comparison <- data.frame(
  Feature = c("Start position", "End position", "Amino acids"),
  UniProt = c(min(reference), max(reference), length(reference)),
  Our_Algorithm = c(min(prediction), max(prediction), length(prediction))
)

cat("\nPD-L1: UniProt vs Our Algorithm\n")
print(comparison, row.names = FALSE)
cat("Maximum mean hydrophobicity:", round(best$Mean_Hydrophobicity, 4), "\n")
cat("Common amino acids:", length(common), "\n")
cat("Reference coverage:", coverage, "%\n")
cat("Prediction overlap:", overlap, "%\n")

# Identify positive windows that do not overlap the reference.
positive <- pdl1$Positive_Windows
outside <- positive[positive$End < min(reference) |
                    positive$Start > max(reference), , drop = FALSE]
cat("Positive windows outside the reference:", nrow(outside), "\n")

# Our algorithm also detects a hydrophobic window at positions 3-21.
# According to UniProt, the signal peptide is located at positions 1-18.
# These two regions share 16 amino acid positions (3-18).
# Hydrophobicity alone cannot distinguish signal peptides
# from transmembrane segments.
# Source: https://www.uniprot.org/uniprotkb/Q9NZQ7/entry

# Display the two regions on the same position axis.
starts <- c(min(reference), min(prediction))
ends <- c(max(reference), max(prediction))
dev.new(width = 10, height = 5)
par(mfrow = c(1, 1), mar = c(5, 10, 4, 2))
plot(NA_real_, NA_real_, xlim = range(c(starts - 2, ends + 2)),
     ylim = c(0.5, 2.5), yaxt = "n", ylab = "",
     xlab = "Amino acid position",
     main = "PD-L1: UniProt vs Our Prediction")
rect(starts - 0.5, c(1.7, 0.7), ends + 0.5, c(2.3, 1.3),
     col = c("#E7CDA9", "#AEC9BA"), border = NA)
axis(2, at = c(2, 1), labels = c("UniProt", "Our Algorithm"), las = 1)
text((starts + ends) / 2, c(2, 1), paste(starts, ends, sep = "-"))
mtext(paste("Reference coverage:", coverage, "%"), side = 3, line = 0.3)


# 15. Interactive protein sequence analysis
# Enter one or more protein sequences through standard input.
# Each sequence is validated and analyzed independently.

run_standard_input <- function() {

  print_horizontal(hydrophobicity_table[, setdiff(names(hydrophobicity_table), "Amino_Acid"), drop = FALSE])

  cat("\nAccepted amino acid symbols:\n")
  cat(paste(names(hydrophobicity), collapse = " "), "\n")

  cat("\nMinimum sequence length: 19 amino acids.\n")
  cat("Longer sequences are accepted.\n")
  cat("Amino acids may appear more than once.\n")
  cat("Uppercase and lowercase letters are accepted.\n")
  cat("Numbers and unsupported symbols are not accepted.\n")

  sequences <- character()

  if (interactive()) {

    repeat {

      sequence <- readline("\nEnter protein sequence: ")

      sequence <- toupper(sequence)
      sequence <- gsub("[[:space:]]", "", sequence)

      amino_acids <- strsplit(sequence, "")[[1]]

      invalid <- setdiff(
        amino_acids,
        names(hydrophobicity)
      )

      # Validate the sequence before adding it.

      if (length(invalid) > 0) {

        cat(
          "Invalid amino acid symbols:",
          paste(invalid, collapse = ", "),
          "\n"
        )

        cat("Please enter a valid sequence.\n")
        next
      }

      if (nchar(sequence) < window_size) {

        cat("At least 19 amino acids are required.\n")
        next
      }

      sequences <- c(sequences, sequence)

      cat("\nSequence accepted.\n")
      cat("Sequence length:", nchar(sequence), "amino acids.\n")
      cat("Sequences entered:", length(sequences), "\n")

      # Choose whether to start the analysis or add another sequence.

      cat("\nChoose an option:\n")
      cat("1 - Run analysis\n")
      cat("2 - Add another protein sequence\n")

      repeat {

        choice <- trimws(
          readline("Enter your choice (1 or 2): ")
        )

        if (choice %in% c("1", "2")) {
          break
        }

        cat("Invalid choice. Please enter 1 or 2.\n")
      }

      if (choice == "1") {
        break
      }
    }

  } else {

    connection <- file("stdin", open = "r")

    on.exit(close(connection))

    sequences <- readLines(connection, warn = FALSE)

    sequences <- sequences[
      nzchar(trimws(sequences))
    ]
  }

  # Analyze each protein sequence independently.

  results <- list()

  for (i in seq_along(sequences)) {

    result <- tryCatch(

      analyze_protein(
        sequences[i],
        paste("Protein", i),
        show_plots = interactive()
      ),

      error = function(e) {
        cat(conditionMessage(e), "\n")
        NULL
      }
    )

    results[i] <- list(result)
  }

  invisible(results)
}


# Run the last command separately when pasting code into the R console.
# Enter a protein sequence and press Enter.
# Select 1 and press Enter to analyze, or select 2 to add another sequence.

input_results <- run_standard_input()
