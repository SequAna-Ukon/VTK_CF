
#!/usr/bin/env Rscript

# ============================================================
# Differential expression analysis
# Kallisto + tximport + DESeq2
#
# Automatically performs all pairwise comparisons between
# groups in the selected metadata column.
#
# Outputs:
#   - DE results for each comparison
#   - Significant gene lists
#   - One volcano plot per comparison (PDF)
#   - One heatmap per comparison (PDF)
#   - One MA plot per comparison (PDF)
#   - Venn diagram (PDF)
#   - Redundant and unique significant gene lists
# ============================================================


# ------------------------------------------------------------
# 1. Load libraries
# ------------------------------------------------------------

suppressPackageStartupMessages({

    library(optparse)
    library(dplyr)
    library(GenomicFeatures)
    library(AnnotationDbi)
    library(stringr)
    library(tximport)
    library(DESeq2)
    library(pheatmap)
    library(vsn)
    library(matrixStats)
    library(VennDiagram)
    library(ggplot2)

})


# ------------------------------------------------------------
# 2. Command-line arguments
# ------------------------------------------------------------

option_list <- list(

    optparse::make_option(
        c("-m", "--metadata"),
        type = "character",
        help = "Metadata CSV file"
    ),

    optparse::make_option(
        c("-k", "--kallisto"),
        type = "character",
        help = "Kallisto output directory"
    ),

    optparse::make_option(
        c("-c", "--condition"),
        type = "character",
        help = "Metadata column containing experimental groups"
    ),

    optparse::make_option(
        c("-o", "--outdir"),
        type = "character",
        default = "DE_results",
        help = "Output directory [default: %default]"
    ),

    optparse::make_option(
        c("--organism"),
        type = "character",
        default = "Homo sapiens",
        help = "Organism name [default: %default]"
    ),

    optparse::make_option(
        c("--ensembl-release"),
        dest = "ensembl_release",
        type = "integer",
        default = 107,
        help = "Ensembl release [default: %default]"
    ),

    optparse::make_option(
        c("--padj"),
        type = "double",
        default = 0.01,
        help = "Adjusted p-value threshold [default: %default]"
    )

)

opt <- optparse::parse_args(
    optparse::OptionParser(option_list = option_list)
)


# ------------------------------------------------------------
# 3. Validate arguments and prepare directories
# ------------------------------------------------------------

if (is.null(opt$metadata) ||
    is.null(opt$kallisto) ||
    is.null(opt$condition)) {

    stop("Please provide --metadata, --kallisto and --condition")

}

if (!file.exists(opt$metadata)) {
    stop("Metadata file not found: ", opt$metadata)
}

if (!dir.exists(opt$kallisto)) {
    stop("Kallisto directory not found: ", opt$kallisto)
}

if (opt$padj <= 0 || opt$padj > 1) {
    stop("--padj must be greater than 0 and no greater than 1")
}

ensembl_release <- as.numeric(opt$ensembl_release)

dir.create(
    opt$outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    file.path(opt$outdir, "comparisons"),
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    file.path(opt$outdir, "plots"),
    recursive = TRUE,
    showWarnings = FALSE
)

message("Organism: ", opt$organism)
message("Ensembl release: ", ensembl_release)
message("Condition: ", opt$condition)


# ------------------------------------------------------------
# 4. Create tx2gene using Ensembl
# ------------------------------------------------------------

message("\nCreating transcript-to-gene annotation...")

txdb <- GenomicFeatures::makeTxDbFromEnsembl(
    organism = opt$organism,
    release = ensembl_release
)

k <- AnnotationDbi::keys(
    txdb,
    keytype = "TXNAME"
)

tx2gene <- AnnotationDbi::select(
    txdb,
    keys = k,
    columns = "GENEID",
    keytype = "TXNAME"
)

tx2gene <- tx2gene %>%
    dplyr::filter(
        !is.na(TXNAME),
        !is.na(GENEID)
    ) %>%
    dplyr::distinct(
        TXNAME,
        .keep_all = TRUE
    )

message(
    "Transcript-to-gene annotation: ",
    nrow(tx2gene),
    " transcripts"
)


# ------------------------------------------------------------
# 5. Load metadata
# ------------------------------------------------------------

message("\nLoading metadata...")

samples <- read.csv(
    opt$metadata,
    header = TRUE,
    check.names = FALSE
)

required_columns <- c(
    "dir_name",
    "cell_type",
    "rep",
    opt$condition
)

missing_columns <- setdiff(
    required_columns,
    colnames(samples)
)

if (length(missing_columns) > 0) {

    stop(
        "Missing metadata columns: ",
        paste(missing_columns, collapse = ", ")
    )

}

samples <- samples %>%
    dplyr::mutate(
        cell_type = as.factor(cell_type),
        rep = as.factor(rep)
    )

samples[[opt$condition]] <- as.factor(
    samples[[opt$condition]]
)

if (anyDuplicated(samples$dir_name)) {
    stop("Duplicate dir_name values in metadata")
}

samples[[opt$condition]] <- droplevels(
    samples[[opt$condition]]
)

groups <- levels(
    samples[[opt$condition]]
)

if (length(groups) < 2) {
    stop("At least two experimental groups are required")
}

message(
    "Groups: ",
    paste(groups, collapse = ", ")
)


# ------------------------------------------------------------
# 6. Locate Kallisto abundance files
# ------------------------------------------------------------

message("\nLocating Kallisto files...")

files <- file.path(
    opt$kallisto,
    samples$dir_name,
    "abundance.h5"
)

if (!all(file.exists(files))) {

    stop(
        "Missing Kallisto files:\n",
        paste(files[!file.exists(files)], collapse = "\n")
    )

}

# Original sample naming convention
samples$sample_name <- stringr::str_c(
    samples$dir_name,
    "_",
    samples$cell_type,
    "_",
    samples[[opt$condition]],
    "_",
    samples$rep
)

if (anyDuplicated(samples$sample_name)) {
    stop("Duplicate sample names generated from metadata")
}

names(files) <- samples$sample_name

rownames(samples) <- samples$sample_name

message("Kallisto files found: ", length(files))


# ------------------------------------------------------------
# 7. Import Kallisto data
# ------------------------------------------------------------

message("\nImporting Kallisto data...")

txi <- tximport::tximport(
    files,
    type = "kallisto",
    tx2gene = tx2gene
)


# ------------------------------------------------------------
# 8. Create DESeq2 object
# ------------------------------------------------------------

message("\nCreating DESeq2 object...")

design_formula <- stats::as.formula(
    paste("~", opt$condition)
)

dds <- DESeq2::DESeqDataSetFromTximport(
    txi,
    colData = samples,
    design = design_formula
)

# Remove genes without counts
dds <- dds[
    rowSums(DESeq2::counts(dds)) > 0,
]

# Fit model
message("\nRunning DESeq2...")

dds <- DESeq2::DESeq(dds)

# Overall results
overall_res <- DESeq2::results(dds)

utils::write.csv(
    as.data.frame(overall_res),
    file.path(opt$outdir, "DESeq2_overall_results.csv")
)


# ------------------------------------------------------------
# 9. Variance stabilizing transformation
# ------------------------------------------------------------

message("\nPerforming variance stabilizing transformation...")

vsd <- DESeq2::vst(
    dds,
    blind = FALSE
)

vsd_matrix <- SummarizedExperiment::assay(vsd)


# ------------------------------------------------------------
# 10. Generate all pairwise comparisons
# ------------------------------------------------------------

comparisons <- utils::combn(
    groups,
    2,
    simplify = FALSE
)

message(
    "\nNumber of pairwise comparisons: ",
    length(comparisons)
)

sig_gene_lists <- list()
all_results <- list()

comparison_summary <- data.frame()


# ------------------------------------------------------------
# 11. Run each comparison
# ------------------------------------------------------------

for (comparison in comparisons) {

    group1 <- comparison[1]
    group2 <- comparison[2]

    comparison_name <- paste(
        group2,
        "vs",
        group1,
        sep = "_"
    )

    message("\n===================================")
    message("Comparison: ", comparison_name)
    message("===================================")

    # Results directory
    comparison_dir <- file.path(
        opt$outdir,
        "comparisons",
        comparison_name
    )

    dir.create(
        comparison_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    # Plot directory
    plot_dir <- file.path(
        opt$outdir,
        "plots",
        comparison_name
    )

    dir.create(
        plot_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )


    # --------------------------------------------------------
    # 11.1 DESeq2 results
    # --------------------------------------------------------

    res <- DESeq2::results(
        dds,
        contrast = c(
            opt$condition,
            group2,
            group1
        ),
        alpha = opt$padj
    )

    res_df <- as.data.frame(res)

    res_df$gene_id <- rownames(res_df)

    res_df <- res_df %>%
        dplyr::select(
            gene_id,
            dplyr::everything()
        )

    utils::write.csv(
        res_df,
        file.path(
            comparison_dir,
            paste0(comparison_name, "_DE_results.csv")
        ),
        row.names = FALSE
    )

    all_results[[comparison_name]] <- res_df


    # --------------------------------------------------------
    # 11.2 Significant genes
    # --------------------------------------------------------

    sig_res <- res_df %>%
        dplyr::filter(
            !is.na(padj),
            padj <= opt$padj
        )

    sig_genes <- sig_res$gene_id

    sig_gene_lists[[comparison_name]] <- sig_genes

    message("Significant genes: ", length(sig_genes))

    utils::write.csv(
        sig_res,
        file.path(
            comparison_dir,
            paste0(comparison_name, "_significant_genes.csv")
        ),
        row.names = FALSE
    )

    utils::write.table(
        sig_genes,
        file.path(
            comparison_dir,
            paste0(comparison_name, "_significant_genes.txt")
        ),
        quote = FALSE,
        row.names = FALSE,
        col.names = FALSE
    )


    # --------------------------------------------------------
    # 11.3 MA plot (PDF)
    # --------------------------------------------------------

    grDevices::pdf(
        file.path(
            plot_dir,
            paste0(comparison_name, "_MAplot.pdf")
        ),
        width = 7,
        height = 6
    )

    DESeq2::plotMA(
        res,
        ylim = c(-5, 5),
        main = comparison_name
    )

    grDevices::dev.off()


    # --------------------------------------------------------
    # 11.4 Volcano plot (PDF)
    # --------------------------------------------------------

    volcano_df <- res_df %>%
        dplyr::filter(
            !is.na(log2FoldChange),
            !is.na(padj)
        ) %>%
        dplyr::mutate(
            neg_log10_padj = -log10(
                pmax(padj, .Machine$double.xmin)
            ),
            significance = ifelse(
                padj <= opt$padj,
                "Significant",
                "Not significant"
            )
        )

    volcano_plot <- ggplot2::ggplot(
        volcano_df,
        ggplot2::aes(
            x = log2FoldChange,
            y = neg_log10_padj,
            colour = significance
        )
    ) +

        ggplot2::geom_point(
            alpha = 0.65,
            size = 1.2
        ) +

        ggplot2::geom_hline(
            yintercept = -log10(opt$padj),
            linetype = "dashed"
        ) +

        ggplot2::geom_vline(
            xintercept = 0,
            linetype = "dashed"
        ) +

        ggplot2::labs(
            title = comparison_name,
            x = "Log2 fold change",
            y = "-Log10 adjusted p-value",
            colour = "Expression"
        ) +

        ggplot2::theme_classic() +

        ggplot2::theme(
            plot.title = ggplot2::element_text(
                hjust = 0.5,
                face = "bold"
            )
        )

    ggplot2::ggsave(
        filename = file.path(
            plot_dir,
            paste0(comparison_name, "_volcano.pdf")
        ),
        plot = volcano_plot,
        width = 7,
        height = 6,
        device = "pdf"
    )


    # --------------------------------------------------------
    # 11.5 Heatmap (PDF)
    # --------------------------------------------------------

    if (length(sig_genes) > 0) {

        # Select samples belonging to the two groups
        selected_samples <- samples[
            samples[[opt$condition]] %in% c(group1, group2),
            ,
            drop = FALSE
        ]

        # Preserve VST matrix sample order
        selected_sample_names <- colnames(vsd_matrix)[
            colnames(vsd_matrix) %in% rownames(selected_samples)
        ]

        selected_samples <- selected_samples[
            selected_sample_names,
            ,
            drop = FALSE
        ]

        # Select significant genes
        selected_genes <- intersect(
            sig_genes,
            rownames(vsd_matrix)
        )

        heatmap_matrix <- vsd_matrix[
            selected_genes,
            selected_sample_names,
            drop = FALSE
        ]

        if (nrow(heatmap_matrix) > 0) {

            # Standardise expression by gene
            heatmap_matrix <- t(
                scale(t(heatmap_matrix))
            )

            # Replace undefined values
            heatmap_matrix[!is.finite(heatmap_matrix)] <- 0

            # Sample annotations
            annotation_col <- data.frame(
                Group = selected_samples[[opt$condition]]
            )

            rownames(annotation_col) <- rownames(selected_samples)

            grDevices::pdf(
                file = file.path(
                    plot_dir,
                    paste0(comparison_name, "_heatmap.pdf")
                ),
                width = 9,
                height = 8
            )

            pheatmap::pheatmap(
                heatmap_matrix,
                cluster_rows = TRUE,
                cluster_cols = TRUE,
                show_rownames = FALSE,
                show_colnames = TRUE,
                annotation_col = annotation_col,
                main = comparison_name
            )

            grDevices::dev.off()

        }

    } else {

        message("No significant genes: heatmap skipped")

    }


    # --------------------------------------------------------
    # 11.6 Comparison summary
    # --------------------------------------------------------

    comparison_summary <- rbind(
        comparison_summary,
        data.frame(
            comparison = comparison_name,
            group1 = group1,
            group2 = group2,
            total_genes = nrow(res_df),
            significant_genes = length(sig_genes)
        )
    )

}


# ------------------------------------------------------------
# 12. Redundant and unique significant gene lists
# ------------------------------------------------------------

message("\nPreparing significant gene lists...")

sig_genes_redundant <- unlist(
    sig_gene_lists,
    use.names = FALSE
)

sig_genes_unique <- unique(
    sig_genes_redundant
)

message(
    "Redundant significant genes: ",
    length(sig_genes_redundant)
)

message(
    "Unique significant genes: ",
    length(sig_genes_unique)
)

utils::write.table(
    sig_genes_redundant,
    file.path(opt$outdir, "sig_genes_redundant.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)

utils::write.table(
    sig_genes_unique,
    file.path(opt$outdir, "sig_genes_unique.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)


# ------------------------------------------------------------
# 13. Venn diagram (PDF)
# ------------------------------------------------------------

message("\nGenerating Venn diagram...")

if (length(sig_gene_lists) >= 2 &&
    length(sig_gene_lists) <= 5) {

    venn.plot <- VennDiagram::venn.diagram(
        x = sig_gene_lists,
        filename = NULL,
        fill = c(
            "red",
            "blue",
            "green",
            "orange",
            "purple"
        )[seq_along(sig_gene_lists)],
        alpha = 0.5,
        cex = 1.2,
        cat.cex = 1.0,
        main = "DEGs across comparisons"
    )

    grDevices::pdf(
        file.path(opt$outdir, "DEGs_venn.pdf"),
        width = 9,
        height = 8
    )

    grid::grid.draw(venn.plot)

    grDevices::dev.off()

} else {

    message("Venn diagram skipped: use 2-5 comparisons.")

}


# ------------------------------------------------------------
# 14. Combined results and summary
# ------------------------------------------------------------

message("\nSaving combined results...")

combined_results <- dplyr::bind_rows(
    lapply(
        names(all_results),
        function(x) {

            result <- all_results[[x]]
            result$comparison <- x
            result

        }
    )
)

utils::write.csv(
    combined_results,
    file.path(opt$outdir, "all_comparisons_DE_results.csv"),
    row.names = FALSE
)

utils::write.csv(
    comparison_summary,
    file.path(opt$outdir, "comparison_summary.csv"),
    row.names = FALSE
)


# ------------------------------------------------------------
# 15. Finish
# ------------------------------------------------------------

message("\n===================================")
message("Differential expression completed")
message("===================================")

message("Output directory: ", normalizePath(opt$outdir))

message("Comparisons performed: ", length(comparisons))

message("Unique significant genes: ", length(sig_genes_unique))
