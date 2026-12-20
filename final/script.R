suppressPackageStartupMessages({
    library(dplyr)
    library(edgeR)
    library(ggplot2)
    library(ggrepel)
    library(ggridges)
    library(limma)
    library(patchwork)
    library(purrr)
    library(readr)
    library(stringr)
    library(tidyr)
})
options(dplyr.summarise.inform = FALSE, width = 90)
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

output <- function(x, name) {
    write_csv(x, file.path("results", paste0(name, ".csv")))
}

metadata <- read_tsv("data/07_henriksen_metadata.tsv", show_col_types = FALSE)
raw_counts <- readxl::read_excel("data/07_henriksen_counts.xlsx")
stopifnot(
    !anyNA(metadata),
    !anyDuplicated(metadata$library_name),
    !anyDuplicated(metadata$sample_title),
    !anyDuplicated(raw_counts[[1]]),
    setequal(names(raw_counts)[-c(1, 2)], metadata$library_name),
    all(metadata$tissue == "Trachea"),
    all(metadata$organism == "Sus scrofa")
)

metadata <- metadata |> mutate(
    physique = factor(physique, c("lean", "obese")),
    infection = factor(infection, c("mock", "IAV")),
    group = factor(
        paste(physique, infection, sep = "_"),
        c("lean_mock", "lean_IAV", "obese_mock", "obese_IAV")
    ),
    animal = str_remove(library_name, "LowerT")
)
genes <- tibble(
    id = as.character(raw_counts[[1]]),
    symbol = str_remove_all(raw_counts[[2]], "'")
)
count_matrix <- as.matrix(raw_counts[metadata$library_name])
rownames(count_matrix) <- genes$id
stopifnot(
    !anyNA(metadata),
    !anyNA(genes$id),
    all(is.finite(count_matrix)),
    all(count_matrix >= 0),
    all(colSums(count_matrix) > 0),
    identical(colnames(count_matrix), metadata$library_name),
    all(str_extract(metadata$sample_title, "[0-9]+$") == metadata$animal)
)
print(table(metadata$physique, metadata$infection))
cat(
    nrow(count_matrix),
    "генов,",
    ncol(count_matrix),
    "образцов. Дробных значений:",
    sum(count_matrix != round(count_matrix)),
    "из",
    length(count_matrix)
)

ink <- "#192A49"
teal <- "#007C7D"
coral <- "#C04433"
purple <- "#7051AD"
blue <- "#285EAE"
muted <- "#B6C2D3"
group_names <- c("Без ожирения", "С ожирением")
condition_names <- c("Контроль", "Грипп A")
cohort <- c(lean = teal, obese = coral)
group_facet <- labeller(
    physique = as_labeller(set_names(group_names, c("lean", "obese")))
)

theme_set(
    theme_minimal(base_size = 17, base_family = "Arial")
    + theme(
        text = element_text(colour = ink),
        axis.text = element_text(colour = ink, size = 14),
        axis.title = element_text(size = 16),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E5EBF3"),
        panel.spacing = grid::unit(1.3, "lines"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text = element_text(face = "bold", size = 17, colour = ink),
        plot.margin = margin(9, 15, 8, 12)
    )
)

preview <- function(file) {
    if (isTRUE(getOption("jupyter.in_kernel"))) {
        IRdisplay::display_png(file = file, width = 990)
    } else if (isTRUE(getOption("knitr.in.progress"))) {
        knitr::include_graphics(file)
    } else {
        message(file)
    }
}

save_plot <- function(plot, name, w = 11.6, h = 5.1) {
    file <- file.path("figures", paste0(name, ".png"))
    ggsave(
        file,
        plot = plot,
        device = ragg::agg_png,
        bg = "white",
        width = w,
        height = h,
        units = "in",
        dpi = 360
    )
    preview(file)
}

save_grid <- function(draw, name, w = 11.6, h = 5.1) {
    file <- file.path("figures", paste0(name, ".png"))
    ragg::agg_png(
        file,
        width = w,
        height = h,
        units = "in",
        res = 360,
        background = "white"
    )
    tryCatch(draw(), finally = grDevices::dev.off())
    preview(file)
}

layout_data <- (
    metadata |>
    group_by(physique, infection) |>
    mutate(place = row_number()) |>
    ungroup()
)

design_plot <- (
    ggplot(layout_data, aes(place, infection))
    + geom_point(aes(colour = physique), size = 12)
    + geom_text(aes(label = animal), size = 4.5, colour = "white")
    + geom_text(
        data = count(layout_data, physique, infection),
        aes(x = 10.5, label = paste0("n = ", n)),
        size = 5.5, fontface = "bold", colour = ink
    )
    + facet_wrap(vars(physique), ncol = 1, labeller = group_facet)
    + scale_colour_manual(values = cohort)
    + scale_x_continuous(breaks = 1:9, limits = c(0.35, 11.4))
    + scale_y_discrete(limits = c("IAV", "mock"), labels = rev(condition_names))
    + labs(x = "Номер образца внутри группы", y = "Условие")
    + theme(legend.position = "none", panel.grid.major = element_blank())
)

save_plot(design_plot, "01_design", w = 8.3, h = 4.9)

design <- model.matrix(~ 0 + group, data = metadata)
colnames(design) <- levels(metadata$group)
libraries <- DGEList(count_matrix)
keep <- filterByExpr(libraries, group = metadata$group)
expression_data <- calcNormFactors(libraries[keep, , keep.lib.sizes = FALSE])
log_cpm <- cpm(expression_data, log = TRUE, prior.count = 2)
cat("Генов после фильтрации:", sum(keep), "\n")
print(range(colSums(count_matrix)))
print(range(expression_data$samples$norm.factors))

norm_frame <- function(x, tag) {
    tibble(
        library_name = colnames(x),
        median_log = apply(x, 2, median),
        step = tag
    )
}

before <- cpm(
    expression_data,
    log = TRUE,
    prior.count = 2,
    normalized.lib.sizes = FALSE
)

norm <- bind_rows(
    norm_frame(before, "До TMM"),
    norm_frame(log_cpm, "После TMM")
) |>  # Парсер R кривое говно
    left_join(metadata, by = "library_name") |>  # Парсер R кривое говно
    mutate(step = factor(step, c("До TMM", "После TMM")))
norm |>  # Парсер R кривое говно
    summarise(span = diff(range(median_log)), .by = step) |>  # Парсер R кривое говно
    print()

normalisation_plot <- (
    ggplot(norm, aes(step, median_log, group = animal))
    + geom_line(
        aes(colour = physique), linewidth = 0.8, alpha = 0.65,
        show.legend = FALSE
    )
    + geom_point(aes(colour = physique, shape = infection), size = 3.7)
    + geom_text_repel(
        data = filter(norm, animal %in% c("113", "432"), step == "До TMM"),
        aes(label = animal), nudge_x = -0.23, seed = 4, size = 5
    )
    + scale_shape_manual(values = c(16, 17), labels = condition_names)
    + scale_colour_manual(values = cohort, labels = group_names)
    + scale_x_discrete(expand = expansion(add = 0.4))
    + labs(x = "Этап нормализации", y = "Медиана log₂ CPM по генам")
)

save_plot(normalisation_plot, "02_normalisation", w = 8.1)

contrasts <- makeContrasts(
    lean = lean_IAV - lean_mock,
    obese = obese_IAV - obese_mock,
    interaction = (obese_IAV - obese_mock) - (lean_IAV - lean_mock),
    levels = design
)
voom_data <- voom(expression_data, design)
fit <- eBayes(contrasts.fit(lmFit(voom_data, design), contrasts), robust = TRUE)
cutoff <- log2(1.5)

summarise_fit <- function(key) {
    (
        topTable(fit, coef = key, number = Inf, sort.by = "none", confint = TRUE)
        |> tibble::rownames_to_column("id")
        |> as_tibble()
        |> left_join(genes, by = "id")
        |> transmute(
            id,
            .data$symbol,
            comparison = key,
            effect = .data$logFC,
            low = .data$CI.L,
            high = .data$CI.R,
            statistic = .data$t,
            p_value = .data$P.Value,
            fdr = .data$adj.P.Val,
            hit = .data$fdr < 0.05 & abs(.data$effect) >= cutoff
        )
    )
}

voom_results <- (map(colnames(contrasts), summarise_fit)
    |> list_rbind()
)

overview <- (voom_results
    |> group_by(comparison)
    |> summarise(
        tested = n(),
        significant = sum(fdr < 0.05),
        up = sum(hit & effect > 0),
        down = sum(hit & effect < 0),
        total = sum(hit),
        min_fdr = min(fdr)
    )
)
output(voom_results, "contrasts")
output(overview, "overview")
print(overview)

dds_input <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(expression_data$counts),
    colData = (
        as.data.frame(metadata)
        |> tibble::column_to_rownames("library_name")
    ),
    design = ~ physique * infection
)
dds <- DESeq2::DESeq(dds_input, quiet = TRUE)
print(DESeq2::resultsNames(dds))
term <- "physiqueobese.infectionIAV"
main_term <- "infection_IAV_vs_mock"

check_deseq <- function(key) {
    result <- switch(
        key,
        lean = DESeq2::results(dds, name = main_term, alpha = 0.05),
        obese = DESeq2::results(dds, contrast = list(c(main_term, term)), alpha = 0.05),
        interaction = DESeq2::results(dds, name = term, alpha = 0.05)
    )
    tibble(
        id = rownames(result),
        comparison = key,
        wald = result$stat,
        p_raw = result$pvalue,
        deseq_fc = result$log2FoldChange,
        deseq_fdr = result$padj,
        deseq_hit = (
            !is.na(.data$deseq_fdr)
            & .data$deseq_fdr < 0.05
            & abs(.data$deseq_fc) >= cutoff
        )
    )
}

model_results <- (
    map(c("lean", "obese", "interaction"), check_deseq)
    |> list_rbind()
    |> left_join(voom_results, by = c("id", "comparison"))
)

checks <- (
    model_results
    |> group_by(comparison)
    |> summarise(
        up = sum(deseq_hit & deseq_fc > 0),
        down = sum(deseq_hit & deseq_fc < 0),
        voom = sum(hit),
        deseq = sum(deseq_hit),
        shared = sum(hit & deseq_hit)
    )
)
print(checks)
output(checks, "model_summary")
output(model_results, "alternative_models")

volcano <- (
    model_results
    |> filter(comparison != "interaction", is.finite(deseq_fdr))
    |> mutate(
        status = case_when(
            !deseq_hit ~ "Вне отбора",
            deseq_fc > 0 ~ "Повышение",
            TRUE ~ "Снижение"
        ),
        panel = factor(
            comparison,
            c("lean", "obese"),
            group_names
        ),
        height = -log10(pmax(deseq_fdr, 1e-300))
    )
    |> arrange(deseq_hit)
)
vol_palette <- c("Снижение" = blue, "Повышение" = coral, "Вне отбора" = muted)

names_to_show <- (
    volcano
    |> filter(deseq_hit)
    |> group_by(panel)
    |> slice_min(deseq_fdr, n = 3, with_ties = FALSE)
    |> ungroup()
)
volcano_plot <- (
    ggplot(volcano, aes(deseq_fc, height))
    + geom_point(
        data = filter(volcano, !deseq_hit),
        colour = muted,
        size = 0.8,
        alpha = 0.4
    )
    + geom_vline(xintercept = c(-cutoff, cutoff), linetype = 2, colour = ink)
    + geom_hline(yintercept = -log10(0.05), linetype = 2, colour = ink)
    + geom_point(
        data = filter(volcano, deseq_hit),
        aes(colour = status),
        size = 2,
        alpha = 0.88
    )
    + geom_text_repel(
        data = names_to_show,
        aes(label = symbol),
        colour = ink,
        size = 5,
        fontface = "bold",
        seed = 2026,
        min.segment.length = 0,
        nudge_y = 0.52
    )
    + scale_colour_manual(values = vol_palette)
    + scale_x_continuous(
        trans = scales::pseudo_log_trans(sigma = 1),
        breaks = c(-6, -2, 0, 2, 6, 20)
    )
    + scale_y_continuous(
        trans = "sqrt",
        breaks = c(0, 1, 3, 6, 12, 20, 27),
        expand = expansion(mult = c(0.03, 0.2))
    )
    + facet_wrap(vars(panel), scales = "free_y")
    + labs(x = "Грипп A относительно контроля, log₂FC", y = "−log₁₀(FDR)")
)

save_plot(volcano_plot, "03_volcano")

lists <- map(
    c("obese", "lean", "interaction"),
    function(key) {
        (
            model_results
            |> filter(comparison == key, deseq_hit)
            |> pull(id)
        )
    }
)
names(lists) <- c("С ожирением", "Без ожирения", "Взаимодействие")
comb <- ComplexHeatmap::make_comb_mat(lists, mode = "distinct")
amount <- ComplexHeatmap::comb_size(comb)
pattern <- ComplexHeatmap::comb_name(comb)
count_table <- tibble(
    pattern = pattern,
    genes = amount,
    members = map_chr(
        pattern,
        function(code) {
            paste(ComplexHeatmap::extract_comb(comb, code), collapse = " ")
        }
    )
)
output(count_table, "intersections")
print(select(count_table, pattern, genes))

draw_upset <- function() {
    upper <- ComplexHeatmap::HeatmapAnnotation(
        "Число генов" = ComplexHeatmap::anno_barplot(
            amount,
            gp = grid::gpar(fill = ink, col = NA),
            border = FALSE,
            height = grid::unit(5.5, "cm"),
            add_numbers = TRUE,
            numbers_rot = 0,
            numbers_gp = grid::gpar(fontsize = 15, fontface = 2),
            axis_param = list(gp = grid::gpar(fontsize = 13))
        ),
        annotation_name_side = "left",
        annotation_name_rot = 90,
        annotation_name_gp = grid::gpar(fontsize = 14)
    )
    plot <- ComplexHeatmap::UpSet(
        comb,
        set_order = seq_along(lists),
        comb_order = order(-amount),
        comb_col = purple,
        pt_size = grid::unit(5, "mm"),
        bg_pt_col = "#D2DAE7",
        row_names_side = "left",
        row_names_max_width = grid::unit(10, "cm"),
        row_labels = paste0(names(lists), "  (", lengths(lists), ")"),
        row_names_gp = grid::gpar(fontsize = 15, col = ink),
        top_annotation = upper,
        right_annotation = NULL,
        column_title = "Точные пересечения списков DESeq2",
        column_title_side = "bottom",
        column_title_gp = grid::gpar(fontsize = 16)
    )
    ComplexHeatmap::draw(plot, padding = grid::unit(c(4, 34, 10, 5), "mm"))
}

save_grid(draw_upset, "04_upset", w = 10.1, h = 4.8)

common <- (
    model_results
    |> filter(comparison == "interaction", hit, deseq_hit)
)
print(
    common
    |> select(symbol, effect, low, high, fdr, deseq_fc, deseq_fdr)
)

gene_data <- (
    as_tibble(log_cpm[common$id, ], rownames = "id")
    |> pivot_longer(-id, names_to = "library_name")
    |> left_join(genes, by = "id")
    |> left_join(metadata, by = "library_name")
)

compare_plot <- function(data) {
    (
        ggplot(data, aes(.data$infection, .data$value, colour = .data$physique))
        + ggbeeswarm::geom_quasirandom(
            width = 0.21,
            size = 3.8,
            alpha = 0.9,
            method = "quasirandom"
        )
        + stat_summary(fun = mean, geom = "point", shape = 95, size = 16, colour = ink)
        + scale_x_discrete(labels = condition_names)
        + scale_colour_manual(values = cohort)
        + theme(legend.position = "none", panel.grid.major.x = element_blank())
        + labs(x = "Условие", y = "Экспрессия, log₂ CPM")
    )
}

p_genes <- (
    compare_plot(gene_data)
    + facet_grid(
        symbol ~ physique,
        scales = "free_y",
        labeller = group_facet
    )
    + theme(strip.text.y = element_text(angle = 0, size = 14))
)

save_plot(p_genes, "05_interaction", w = 8.6, h = 5.3)

processes <- (
    read_tsv("data/go_bp.tsv.gz", show_col_types = FALSE)
    |> mutate(id = as.character(id))
    |> filter(id %in% rownames(expression_data))
    |> distinct(id, go_id, .keep_all = TRUE)
)

sets <- (
    processes
    |> count(go_id, term, name = "size")
    |> filter(between(size, 10, 500))
)

background <- n_distinct(processes$id)

selected <- (
    model_results
    |> filter(comparison != "interaction")
    |> select(id, comparison, voom = hit, deseq = deseq_hit)
    |> pivot_longer(
        c(voom, deseq),
        names_to = "method",
        values_to = "selected"
    )
    |> filter(selected)
)

enrich <- function(data, key) {
    match_bp <- semi_join(processes, data, by = "id")
    target <- n_distinct(match_bp$id)
    (
        sets
        |> left_join(count(match_bp, .data$go_id), by = "go_id")
        |> mutate(
            n = replace_na(.data$n, 0L),
            annotated = target,
            expected = target * .data$size / background,
            p = phyper(
                .data$n - 1,
                .data$size,
                background - .data$size,
                target,
                lower.tail = FALSE
            ),
            fdr = p.adjust(.data$p, "BH")
        )
    )
}

ora <- (
    selected
    |> group_by(method, comparison)
    |> group_modify(enrich)
    |> ungroup()
    |> arrange(fdr, p)
)

output(ora, "go_bp")

annotated <- (
    selected
    |> inner_join(processes, by = "id", relationship = "many-to-many")
    |> left_join(genes, by = "id")
)
output(annotated, "gene_annotations")
cat("Фон:", background, "генов. Категорий:", nrow(sets), "\n")

(
    ora
    |> group_by(method, comparison)
    |> summarise(annotated = first(annotated), discoveries = sum(fdr < 0.05))
    |> print()
)
print(
    ora
    |> filter(go_id == "GO:0051607")
    |> select(-term)
)
print(
    ora
    |> slice_head(n = 10)
    |> select(go_id, term, n, fdr)
)

go_labels <- c(
    "GO:0051607" = "Защита от вируса",
    "GO:0009615" = "Ответ на вирус",
    "GO:0045087" = "Врождённый иммунитет",
    "GO:0140888" = "Передача сигнала интерферона",
    "GO:0019221" = "Передача сигналов цитокинов",
    "GO:0009607" = "Ответ на биотический стимул",
    "GO:0006952" = "Защитная реакция",
    "GO:0002250" = "Адаптивный иммунитет",
    "GO:0003341" = "Движение ресничек",
    "GO:0006412" = "Трансляция",
    "GO:0042254" = "Биогенез рибосом",
    "GO:0009060" = "Аэробное дыхание"
)

ora_data <- (
    ora
    |> filter(
        comparison == "obese",
        method == "deseq",
        go_id %in% names(go_labels)[1:7]
    )
    |> mutate(ratio = n / expected, label = reorder(go_labels[go_id], ratio))
)

p_ora <- (
    ggplot(ora_data, aes(ratio, label))
    + geom_vline(xintercept = 1, linetype = 2, colour = ink)
    + geom_segment(
        aes(x = 1, xend = ratio, yend = label),
        colour = "#CCD6E6",
        linewidth = 1.4
    )
    + geom_point(aes(size = n, colour = -log10(fdr)))
    + scale_size_continuous(
        name = "Число генов",
        range = c(4, 12),
        breaks = c(5, 15, 30)
    )
    + scale_colour_gradient(
        name = "−log₁₀(FDR)",
        low = "#E6873D",
        high = "#53228C",
        breaks = 2:4
    )
    + scale_x_continuous(breaks = 1:10, expand = expansion(add = 0.55))
    + labs(x = "Наблюдаемое число генов / ожидаемое", y = "Процесс GO")
    + theme(
        legend.title = element_text(size = 14),
        panel.grid.major.y = element_blank()
    )
)

save_plot(p_ora, "06_ora", w = 10.1)

pathways <- split(processes$id, processes$go_id)

ranked <- function(key) {
    rows <- (
        model_results
        |> filter(
            .data$comparison == key,
            is.finite(.data$wald),
            is.finite(.data$p_raw)
        )
        |> arrange(desc(.data$wald), .data$id)
    )
    stats::setNames(rows$wald, rows$id)
}

keys <- c("lean", "obese", "interaction")
ranks <- set_names(map(keys, ranked), keys)
print(lengths(ranks))

gsea_one <- function(key) {
    set.seed(2026 + match(key, keys))
    (
        fgsea::fgseaMultilevel(
            pathways = pathways,
            stats = ranks[[key]],
            minSize = 10,
            maxSize = 500,
            eps = 1e-12,
            nPermSimple = 5000,
            BPPARAM = BiocParallel::SerialParam()
        )
            |> as_tibble()
            |> rename(go_id = "pathway")
            |> mutate(
                comparison = key,
                core = map_chr(.data$leadingEdge, paste, collapse = " ")
            )
            |> select(-all_of("leadingEdge"))
            |> left_join(distinct(
                processes,
                .data$go_id,
                .data$term
            ),
            by = "go_id"
        )
    )
}

gsea <- map(keys, gsea_one) |> list_rbind()
output(gsea, "gsea")

(
    gsea
    |> group_by(comparison)
    |> summarise(
        tested = n(),
        missing = sum(is.na(padj)),
        positive = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
        negative = sum(padj < 0.05 & NES < 0, na.rm = TRUE)
    )
    |> print()
)

(
    gsea
    |> filter(go_id == "GO:0051607")
    |> select(comparison, size, ES, NES, padj)
    |> print()
)

ridge_sets <- go_labels[c(1, 3, 9, 10, 11)]

ridge <- (
    processes
    |> filter(go_id %in% names(ridge_sets))
    |> inner_join(
        filter(model_results, comparison != "interaction", is.finite(p_raw)),
        by = "id",
        relationship = "many-to-many"
    )
    |> mutate(
        process = factor(ridge_sets[go_id], levels = rev(ridge_sets)),
        physique = factor(comparison, c("lean", "obese"))
    )
)

p_ridge <- (
    ggplot(ridge, aes(wald, process, fill = physique))
    + geom_density_ridges(
        alpha = 0.8,
        colour = "white",
        scale = 1.45,
        bandwidth = 0.37,
        rel_min_height = 0.005,
        quantile_lines = TRUE,
        quantiles = 2,
        vline_color = ink,
        vline_width = 0.6
    )
    + geom_vline(xintercept = 0, linetype = 2, colour = ink)
    + scale_fill_manual(values = cohort)
    + facet_wrap(vars(physique), labeller = group_facet)
    + scale_y_discrete(expand = expansion(add = c(0.25, 1.65)))
    + labs(x = "Статистика Вальда для эффекта гриппа", y = "Процесс GO")
    + theme(legend.position = "none", panel.grid.major.y = element_blank())
)

save_plot(p_ridge, "07_ridgeline")

ids <- (
    processes
    |> filter(go_id == "GO:0051607")
    |> pull(id)
)

curve_data <- function(key) {
    res <- fgsea::plotEnrichmentData(ids, ranks[[key]])
    list(
        line = mutate(as_tibble(res$curve), comparison = key),
        tick = mutate(as_tibble(res$ticks), comparison = key)
    )
}

parts <- map(keys, curve_data)

curves <- map(parts, "line") |> list_rbind()

ticks <- map(parts, "tick") |> list_rbind()
curve_cols <- c(cohort, interaction = purple)

pretty_curve <- (
    gsea
    |> filter(go_id == "GO:0051607")
    |> arrange(match(comparison, keys))
    |> mutate(
        label = sprintf(
            "%s     NES %.2f     FDR %.2g",
            c(group_names, "Взаимодействие"),
            NES,
            padj
        )
    )
)
panels_curve <- set_names(pretty_curve$label, keys)
curves$comparison <- factor(curves$comparison, keys)
ticks$comparison <- factor(ticks$comparison, keys)

p_curve <- (
    ggplot(curves, aes(rank, ES, colour = comparison))
    + geom_hline(yintercept = 0, colour = "#9CAAC0")
    + geom_line(linewidth = 1.1)
    + geom_segment(
        data = ticks,
        aes(xend = rank, y = -0.22, yend = -0.08),
        linewidth = 0.45
    )
    + facet_wrap(
        vars(comparison),
        ncol = 1,
        labeller = labeller(comparison = as_labeller(panels_curve))
    )
    + scale_colour_manual(values = curve_cols)
    + scale_y_continuous(breaks = c(0, 0.3, 0.6))
    + scale_x_continuous(breaks = seq(0, 15000, 3000))
    + labs(x = "Позиция гена в порядке убывания статистики Вальда", y = "ES")
    + theme(
        strip.text = element_text(size = 14, face = "bold", hjust = 0),
        panel.spacing = grid::unit(0.35, "lines"),
        legend.position = "none"
    )
)

save_plot(p_curve, "08_gsea_curve", w = 9.2, h = 5.7)

positions <- (
    read_tsv("data/positions.tsv", show_col_types = FALSE)
    |> mutate(
        id = as.character(id),
        chr = factor(chr, c(1:18, "X", "Y")),
        mid = (start + end) / 2,
        bin = floor((mid - 1) / 5e6)
    )
    |> filter(id %in% rownames(expression_data))
)
stopifnot(!anyDuplicated(positions$id), !anyNA(positions$chr))

windows <- positions |> count(chr, bin, name = "size")

scan_genome <- function(data, key) {
    chosen <- semi_join(positions, data, by = "id")
    (
        windows
        |> left_join(count(chosen, .data$chr, .data$bin), by = c("chr", "bin"))
        |> mutate(
            n = replace_na(.data$n, 0L),
            mapped = nrow(chosen),
            p = phyper(
                .data$n - 1,
                .data$size,
                nrow(positions) - .data$size,
                nrow(chosen),
                lower.tail = FALSE
            ),
            fdr = p.adjust(.data$p, "BH")
        )
    )
}

scan_results <- (
    selected
    |> group_by(method, comparison)
    |> group_modify(scan_genome)
    |> ungroup()
)
output(scan_results, "windows")
cat(nrow(positions), "генов с координатами,", nrow(windows), "окон\n")
(
    scan_results
    |> group_by(method, comparison)
    |> summarise(mapped = first(mapped), min_fdr = min(fdr), hits = sum(fdr < 0.05))
    |> print()
)

chromosomes <- read_tsv("data/chromosomes.tsv", show_col_types = FALSE)
bounds <- chromosomes$length_bp[match(positions$chr, chromosomes$chr)]
stopifnot(all(positions$start > 0), all(positions$end <= bounds))

tracks <- (
    model_results
    |> filter(comparison != "interaction", deseq_hit)
    |> inner_join(positions, by = "id")
    |> mutate(mb = mid / 1e6)
)
output(tracks, "chromosome_hits")

draw_circle <- function() {
    circlize::circos.clear()
    on.exit(circlize::circos.clear())
    circlize::circos.par(
        start.degree = 90,
        gap.degree = 2,
        cell.padding = c(0, 0, 0, 0),
        track.margin = c(0.012, 0.012)
    )
    circlize::circos.initialize(
        factors = factor(chromosomes$chr, levels = chromosomes$chr),
        xlim = cbind(0, chromosomes$length_bp / 1e6)
    )
    circlize::circos.trackPlotRegion(
        ylim = c(0, 1),
        track.height = 0.125,
        bg.border = NA,
        bg.col = rep(c("#DBE5F2", "#EEF3F8"), 10),
        panel.fun = function(x, y) {
            key <- circlize::get.cell.meta.data("sector.index")
            mid <- circlize::get.cell.meta.data("xcenter")
            circlize::circos.text(
                mid,
                0.5,
                key,
                niceFacing = TRUE,
                facing = "bending.inside",
                cex = 0.97,
                font = 2,
                col = ink
            )
        }
    )
    for (key in c("obese", "lean")) {
        circlize::circos.trackPlotRegion(
            ylim = c(0, 1),
            track.height = 0.19,
            bg.border = NA,
            bg.col = "#F2F5FA",
            panel.fun = function(x, y) {
                sector <- circlize::get.cell.meta.data("sector.index")
                mb <- tracks$mb[tracks$chr == sector & tracks$comparison == key]
                if (length(mb) > 0) {
                    circlize::circos.segments(
                        mb,
                        0.04,
                        mb,
                        0.96,
                        col = cohort[[key]],
                        lwd = 2
                    )
                }
            }
        )
    }
    graphics::text(0, 0.11, "Хромосомы", col = ink, font = 2, cex = 1.15)
    graphics::text(0, 0, "Sscrofa11.1", col = ink, cex = 1.05)
    graphics::text(0, -0.12, "Позиция, млн п. н.", col = ink, cex = 0.9)
}

save_grid(draw_circle, "09_circos", w = 5.8, h = 5.8)

offsets <- (
    chromosomes
    |> mutate(
        chr = factor(chr, c(1:18, "X", "Y")),
        span = length_bp / 1e6,
        offset = cumsum(span) - span,
        label = offset + span / 2
    )
)

map_data <- (
    scan_results
    |> filter(method == "deseq")
    |> left_join(offsets, by = "chr")
    |> mutate(
        x = offset + (bin * 5 + pmin(bin * 5 + 5, span)) / 2,
        parity = as.factor(as.integer(chr) %% 2),
        category = factor(comparison, names(cohort), group_names)
    )
)
peak <- slice_min(map_data, p, n = 1)
print(select(peak, comparison, chr, bin, size, n, p, fdr))

p_map <- (
    ggplot(map_data, aes(x, -log10(p)))
    + geom_point(aes(colour = parity), size = 2.5, alpha = 0.85)
    + geom_point(data = peak, colour = coral, size = 4)
    + geom_text_repel(
        data = peak,
        label = "13-я хромосома, 60–65 Мб",
        nudge_x = -520,
        nudge_y = 0.05,
        size = 5,
        seed = 23,
        colour = coral
    )
    + scale_colour_manual(values = c(teal, purple))
    + scale_x_continuous(
        breaks = offsets$label,
        labels = offsets$chr,
        guide = guide_axis(n.dodge = 2),
        expand = expansion(mult = 0.018)
    )
    + scale_y_continuous(expand = expansion(mult = c(0.05, 0.17)))
    + facet_wrap(vars(category), ncol = 1)
    + labs(x = "Хромосома свиньи", y = "Обогащение окна, −log₁₀(p)")
    + theme(legend.position = "none", panel.grid.major.x = element_blank())
)

save_plot(p_map, "10_windows")

highlight <- (
    model_results
    |> filter(comparison == peak$comparison)
    |> inner_join(positions, by = "id")
    |> filter(chr == peak$chr, bin == peak$bin)
    |> arrange(mid)
    |> mutate(gene = factor(symbol, levels = rev(symbol)))
)
output(highlight, "peak_genes")

p_locus <- (
    ggplot(highlight, aes(y = gene, colour = deseq_hit))
    + geom_segment(
        aes(x = start / 1e6, xend = end / 1e6, yend = gene),
        linewidth = 2.2,
        lineend = "round"
    )
    + geom_point(aes(x = mid / 1e6), size = 3.8)
    + scale_x_continuous(limits = c(60, 65), breaks = 60:65)
    + labs(x = "Позиция на хромосоме 13, млн п. н.", y = "Ген")
)

p_fc <- (
    ggplot(highlight, aes(deseq_fc, gene, colour = deseq_hit))
    + geom_vline(xintercept = 0, colour = ink)
    + geom_vline(xintercept = c(-cutoff, cutoff), linetype = 2, colour = ink)
    + geom_segment(aes(x = 0, xend = deseq_fc, yend = gene), linewidth = 1.4)
    + geom_point(size = 4.5)
    + labs(x = "Эффект гриппа, log₂FC", y = "Ген")
    + theme(axis.text.y = element_blank(), axis.title.y = element_blank())
)
p_fc <- p_fc + guides(colour = "none")

p_zoom <- (
    (
        p_locus
        + p_fc
        + plot_layout(guides = "collect")
    )
    & scale_colour_manual(
        values = c("#8495AE", coral),
        labels = c("Вне отбора", "Прошли пороги")
    )
    & theme(legend.position = "top")
)

save_plot(p_zoom, "11_locus", h = 4.8)

writeLines(capture.output(sessionInfo()), "results/session.txt")
print(sessionInfo())
