show_titles <- TRUE
fig_dir <- "analysis/iteration_1/figures_slides"
res_dir <- "analysis/iteration_1/results_slides"
suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(stringr)
    library(readr)
    library(ggplot2)
    library(limma)
    library(edgeR)
})
options(dplyr.summarise.inform = FALSE, width = 90)
dir.create(res_dir, showWarnings = FALSE)
dir.create(fig_dir, showWarnings = FALSE)
output <- function(x, name) {
    write_csv(x, file.path(res_dir, paste0(name, ".csv")))
}

meta <- read_tsv("07_henriksen/07_henriksen_metadata.tsv", show_col_types = FALSE)
raw <- readxl::read_excel("07_henriksen/07_henriksen_counts.xlsx")
stopifnot(
    !anyNA(meta), !anyDuplicated(meta$library_name),
    !anyDuplicated(meta$sample_title), !anyDuplicated(raw[[1]]),
    setequal(names(raw)[-c(1, 2)], meta$library_name),
    all(meta$tissue == "Trachea"), all(meta$organism == "Sus scrofa")
)
meta <- meta |>
    mutate(
        physique = factor(physique, c("lean", "obese")),
        infection = factor(infection, c("mock", "IAV")),
        group = factor(
            paste(physique, infection, sep = "_"),
            c("lean_mock", "lean_IAV", "obese_mock", "obese_IAV")
        ),
        animal = str_remove(library_name, "LowerT")
    )
genes <- tibble(
    id = as.character(raw[[1]]),
    symbol = str_remove_all(raw[[2]], "'")
)
mat <- as.matrix(raw[meta$library_name])
rownames(mat) <- genes$id
stopifnot(
    !anyNA(meta), !anyNA(genes$id), all(is.finite(mat)), all(mat >= 0),
    all(colSums(mat) > 0), identical(colnames(mat), meta$library_name),
    all(str_extract(meta$sample_title, "[0-9]+$") == meta$animal)
)
print(table(meta$physique, meta$infection))
cat(nrow(mat), "генов,", ncol(mat), "образцов. Дробных значений:",
    sum(mat != round(mat)), "из", length(mat), "\n")

design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- levels(meta$group)
d <- DGEList(mat)
keep <- filterByExpr(d, group = meta$group)
d <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
log_cpm <- cpm(d, log = TRUE, prior.count = 2)
pca <- prcomp(t(log_cpm), scale. = FALSE)
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
qc <- meta |>
    mutate(
        total = colSums(mat),
        detected = colSums(mat > 0),
        top_ten = apply(mat, 2, function(x) {
            sum(head(sort(x, decreasing = TRUE), 10)) / sum(x)
        }),
        tmm = d$samples$norm.factors,
        pc_one = pca$x[, 1],
        pc_two = pca$x[, 2]
    )
output(qc, "qc")
cat("Генов после фильтрации:", sum(keep), "\n")
print(sapply(qc[c("total", "detected", "top_ten", "tmm")], range))
print(round(variance[1:5], 2))
print(as.data.frame(qc[c("animal", "group", "pc_one", "pc_two")]))

ink <- "#132D49"
muted <- "#506782"
accent <- "#743DB2"
colours <- c(lean = "#086CA7", obese = "#CD5719")
labels <- c(lean = "Без ожирения", obese = "С ожирением")
condition <- c(mock = "Контроль", IAV = "Грипп A")
dec <- function(x) sub(".", ",", x, fixed = TRUE)
theme_set(theme_minimal(base_size = 17, base_family = "sans") +
  theme(text = element_text(colour = ink),
        plot.title = element_text(face = "bold", size = 25, margin = margin(b = 6)),
        plot.subtitle = element_text(size = 16, colour = muted, margin = margin(b = 10)),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.caption = element_text(size = 13, colour = muted, hjust = 0, margin = margin(t = 10)),
        plot.margin = margin(17, 26, 15, 22), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E0E8F0", linewidth = .38),
        axis.text = element_text(size = 14, colour = ink),
        axis.title = element_text(size = 16), axis.title.x = element_text(margin = margin(t = 8)),
        axis.title.y = element_text(margin = margin(r = 8)),
        strip.background = element_rect(fill = "#ECF2F7", colour = NA),
        strip.text = element_text(size = 15, face = "bold", colour = ink),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0,0,3,0), legend.text = element_text(size = 14),
        legend.title = element_text(size = 13, face = "bold")))
save_plot <- function(plot, name) {
  if (!show_titles) plot <- plot + labs(title = NULL, subtitle = NULL)
  if (!is.null(plot$labels$caption)) plot <- plot + labs(caption = str_wrap(plot$labels$caption, 98))
  path <- file.path(fig_dir, name)
  ggsave(paste0(path, ".png"), plot, device = ragg::agg_png,
         width = 13.33333, height = 7.5, dpi = 216, bg = "white")
  if (capabilities("cairo"))
    ggsave(paste0(path, ".pdf"), plot, device = grDevices::cairo_pdf,
           width = 13.33333, height = 7.5, bg = "white")
  if (isTRUE(getOption("jupyter.in_kernel")))
    IRdisplay::display_png(file = paste0(path, ".png"), width = 960)
  else if (isTRUE(getOption("knitr.in.progress"))) print(plot)
  else message(path, ".png")
}
empty_plot <- function(title, note) ggplot() + theme_void() +
  annotate("text", x = 0, y = 0, label = note, size = 6, colour = muted) +
  labs(title = title) + theme(plot.title = element_text(size = 23, face = "bold", colour = ink),
                               plot.margin = margin(25,25,25,25))
sample_style <- list(
  geom_point(aes(colour = physique, shape = infection), size = 4.7, alpha = .9),
  scale_colour_manual(NULL, values = colours, labels = labels),
  scale_shape_manual(NULL, values = c(mock = 16, IAV = 17), labels = condition),
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)),
  scale_x_continuous(labels = dec, expand = expansion(mult = .11)),
  scale_y_continuous(labels = dec, expand = expansion(mult = .14))
)
tag_samples <- function(df) ggrepel::geom_text_repel(
  data = df, aes(label = animal), seed = 42, size = 5, colour = ink,
  point.padding = .6, box.padding = .5, min.segment.length = 0, segment.color = muted)
p_qc <- ggplot(qc, aes(total / 1e6, top_ten * 100)) + sample_style +
  tag_samples(slice_max(qc, top_ten, n = 2, with_ties = FALSE)) +
  labs(title = "Глубина секвенирования и состав библиотек",
       subtitle = "Подписаны два образца с наибольшей долей отсчётов у десяти самых обильных генов.",
       x = "Сумма отсчётов, млн", y = "Доля десяти генов, %")
save_plot(p_qc, "01_qc")

axis_name <- function(i) dec(sprintf("PC%d  (%.1f %%)", i, variance[i]))
p_pca <- ggplot(qc, aes(pc_one, pc_two)) +
  geom_vline(xintercept = 0, colour = "#AABAC9", linetype = 2) +
  geom_hline(yintercept = 0, colour = "#AABAC9", linetype = 2) +
  sample_style + tag_samples(filter(qc, animal %in% c("435", "108"))) +
  labs(title = "Сходство образцов по экспрессии генов",
       subtitle = sprintf("Каждая точка — одно животное. Первые две компоненты объясняют %s %% вариации.",
                          dec(sprintf("%.1f", sum(variance[1:2])))),
       x = axis_name(1), y = axis_name(2))
save_plot(p_pca, "02_pca")

contrasts <- makeContrasts(
    lean = lean_IAV - lean_mock,
    obese = obese_IAV - obese_mock,
    baseline = obese_mock - lean_mock,
    interaction = (obese_IAV - obese_mock) - (lean_IAV - lean_mock),
    levels = design
)
v <- voom(d, design)
fit <- eBayes(contrasts.fit(lmFit(v, design), contrasts), robust = TRUE)
cutoff <- log2(1.5)
summarise_fit <- function(key) {
    topTable(fit, coef = key, number = Inf, sort.by = "none", confint = TRUE) |>
        tibble::rownames_to_column("id") |>
        as_tibble() |>
        left_join(genes, by = "id") |>
        transmute(
            id, .data$symbol, comparison = key, effect = .data$logFC,
            low = .data$CI.L, high = .data$CI.R, statistic = .data$t,
            p_value = .data$P.Value, fdr = .data$adj.P.Val,
            hit = .data$fdr < 0.05 & abs(.data$effect) >= cutoff
        )
}
de <- map(colnames(contrasts), summarise_fit) |> list_rbind()
overview <- de |>
    group_by(comparison) |>
    summarise(
        tested = n(), significant = sum(fdr < 0.05),
        up = sum(hit & effect > 0), down = sum(hit & effect < 0),
        total = sum(hit), min_fdr = min(fdr)
    )
output(de, "contrasts")
output(overview, "overview")
print(overview)
both <- de |>
    filter(comparison %in% c("lean", "obese")) |>
    select(id, symbol, comparison, effect, hit) |>
    pivot_wider(names_from = comparison, values_from = c(effect, hit))
print(table(both$hit_lean, both$hit_obese))
print(de |> filter(comparison == "interaction") |> arrange(fdr) |> head())

rounded <- calcNormFactors(DGEList(round(d$counts)))
v_round <- voom(rounded, design)
fit_round <- eBayes(
    contrasts.fit(lmFit(v_round, design), contrasts),
    robust = TRUE
)
dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(d$counts),
    colData = as.data.frame(meta) |> tibble::column_to_rownames("library_name"),
    design = ~ physique * infection
)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
print(DESeq2::resultsNames(dds))
term <- "physiqueobese.infectionIAV"
main_term <- "infection_IAV_vs_mock"
check_deseq <- function(key) {
    result <- switch(
        key,
        lean = DESeq2::results(dds, name = main_term, alpha = 0.05),
        obese = DESeq2::results(
            dds, contrast = list(c(main_term, term)), alpha = 0.05
        ),
        interaction = DESeq2::results(dds, name = term, alpha = 0.05)
    )
    tibble(
        id = rownames(result), comparison = key,
        deseq_fc = result$log2FoldChange, deseq_fdr = result$padj,
        deseq_hit = !is.na(.data$deseq_fdr) & .data$deseq_fdr < 0.05 &
            abs(.data$deseq_fc) >= cutoff,
        round_fc = fit_round$coefficients[, key],
        round_fdr = p.adjust(fit_round$p.value[, key], "BH"),
        round_hit = .data$round_fdr < 0.05 & abs(.data$round_fc) >= cutoff
    )
}
sensitivity <- map(c("lean", "obese", "interaction"), check_deseq) |>
    list_rbind() |>
    left_join(de, by = c("id", "comparison"))
checks <- sensitivity |>
    group_by(comparison) |>
    summarise(
        voom = sum(hit), rounded_voom = sum(round_hit),
        changed = sum(hit != round_hit), deseq = sum(deseq_hit),
        shared = sum(hit & deseq_hit), deseq_bh = sum(deseq_fdr < 0.05,
            na.rm = TRUE
        )
    )
print(checks)
output(checks, "sensitivity")
output(sensitivity, "alternative_models")

common <- sensitivity |>
    filter(comparison == "interaction", hit, deseq_hit)
focus <- filter(both, id %in% common$id)
print(common |> select(symbol, effect, low, high, fdr, deseq_fc, deseq_fdr))
print(cor(both$effect_lean, both$effect_obese, method = "spearman"))
gene_label <- function(symbol, id) ifelse(is.na(symbol) | symbol == "", id, symbol)
marked <- common |> arrange(fdr, id) |> slice_head(n = 8) |>
  select(id) |> left_join(both, by = "id")
extent <- max(abs(c(both$effect_lean, both$effect_obese)), 1, na.rm = TRUE) * 1.06
p_pair <- ggplot(both, aes(effect_lean, effect_obese)) +
  geom_hline(yintercept = 0, colour = "#BBCAD8") +
  geom_vline(xintercept = 0, colour = "#BBCAD8") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = ink) +
  geom_point(colour = "#187C90", size = 1.3, alpha = .23) +
  geom_point(data = focus, colour = accent, size = 3.8) +
  ggrepel::geom_label_repel(data = marked, aes(label = gene_label(symbol, id)),
    nudge_x = ifelse(marked$effect_lean > 0, 1.7, -1.7), nudge_y = ifelse(marked$effect_obese > 0, 2, -1), min.segment.length = 0, fill = "white", seed = 42, size = 4.7, fontface = "bold", colour = accent, max.overlaps = Inf) +
  coord_cartesian(xlim = c(-extent, extent), ylim = c(-extent, extent)) +
  labs(title = "Изменение экспрессии при гриппе A в двух группах",
       subtitle = sprintf("Пунктир — равные эффекты. Фиолетовый — гены, прошедшие оба теста взаимодействия (n = %d).", nrow(common)),
       x = "Без ожирения, log₂FC", y = "С ожирением, log₂FC",
       caption = "Каждая точка — ген. В каждой группе заражённых животных сравнивали со своим контролем.")
save_plot(p_pair, "03_effects")

points_plot <- function(frame) {
  ggplot(frame, aes(infection, value, colour = physique)) +
    geom_boxplot(width = .46, alpha = .12, aes(fill = physique),
                 outlier.shape = NA, linewidth = .65) +
    geom_point(position = position_jitter(width = .14, height = 0, seed = 27),
               size = 3.1, alpha = .83) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 3.9,
                 fill = "white", colour = ink, stroke = 1.1) +
    scale_x_discrete(labels = condition) +
    scale_colour_manual(values = colours) + scale_fill_manual(values = colours) +
    scale_y_continuous(labels = dec, expand = expansion(mult = .15)) +
    labs(x = NULL, y = "Экспрессия, log₂ CPM",
         caption = "Точка — животное. Ромб — среднее. Линия в прямоугольнике — медиана, границы — квартили.") +
    theme(legend.position = "none", panel.grid.major.x = element_blank())
}
if (nrow(common)) {
  ranked <- common |> arrange(fdr, id) |>
    mutate(tag = make.unique(gene_label(symbol, id)))
  samples <- as_tibble(log_cpm[ranked$id, , drop = FALSE], rownames = "id") |>
    pivot_longer(-id, names_to = "library_name") |>
    left_join(select(ranked, id, tag), by = "id") |> left_join(meta, by = "library_name")
  for (j in seq_len(ceiling(nrow(ranked)/2))) {
    tags <- ranked$tag[seq(2*j - 1, min(2*j, nrow(ranked)))]
    p_genes <- points_plot(filter(samples, tag %in% tags)) +
      facet_grid(tag ~ physique, scales = "free_y", labeller = labeller(physique = as_labeller(labels))) +
      labs(title = "Экспрессия генов с эффектом взаимодействия",
           subtitle = "Гены прошли пороги отбора в limma-voom и DESeq2. В каждой строке шкала общая для обеих групп.") +
      theme(strip.text.y = element_text(angle = 0))
    save_plot(p_genes, if (j == 1) "04_genes" else sprintf("04_genes_%02d", j))
  }
  print(common |> select(symbol, effect, fdr))
  print(apply(mat[common$id, , drop = FALSE], 1, summary))
} else {
  save_plot(empty_plot("Экспрессия отдельных генов",
    "Нет генов, прошедших пороги взаимодействия в обоих методах."), "04_genes")
}
bp <- read_tsv("07_henriksen/go_bp.tsv.gz", show_col_types = FALSE) |>
    mutate(id = as.character(id)) |>
    filter(id %in% rownames(d))
sets <- bp |>
    count(go_id, term, name = "size") |>
    filter(between(size, 10, 500))
background <- n_distinct(bp$id)
selected <- sensitivity |>
    filter(comparison != "interaction") |>
    select(id, comparison, voom = hit, deseq = deseq_hit) |>
    pivot_longer(c(voom, deseq), names_to = "method", values_to = "selected") |>
    filter(selected)
enrich <- function(data, key) {
    match_bp <- semi_join(bp, data, by = "id")
    target <- n_distinct(match_bp$id)
    sets |>
        left_join(count(match_bp, .data$go_id), by = "go_id") |>
        mutate(
            n = replace_na(.data$n, 0L), annotated = target,
            expected = target * .data$size / background,
            p = phyper(
                .data$n - 1, .data$size, background - .data$size,
                target, lower.tail = FALSE
            ),
            fdr = p.adjust(.data$p, "BH")
        )
}
ora <- selected |>
    group_by(method, comparison) |>
    group_modify(enrich) |>
    ungroup() |>
    arrange(fdr, p)
output(ora, "go_bp")
annotated <- selected |>
    inner_join(bp, by = "id", relationship = "many-to-many") |>
    left_join(genes, by = "id")
output(annotated, "gene_annotations")
cat("Фон:", background, "генов. Категорий:", nrow(sets), "\n")
ora |>
    group_by(method, comparison) |>
    summarise(
        annotated = first(annotated), discoveries = sum(fdr < 0.05)
    ) |>
    print()
print(ora |> filter(go_id == "GO:0051607") |> select(-term))
print(ora |> slice_head(n = 10) |> select(go_id, term, n, fdr))

terms_ru <- c(
    "GO:0051607" = "Защита от вируса",
    "GO:0009615" = "Ответ на вирус",
    "GO:0140546" = "Защита от симбионта",
    "GO:0009607" = "Ответ на биотический стимул",
    "GO:0098542" = "Защита от другого организма",
    "GO:0043207" = "Ответ на внешний\nбиотический стимул"
)
go_chart <- ora |>
    filter(comparison == "obese", method == "deseq") |>
    filter(go_id %in% names(terms_ru)) |>
    mutate(process = factor(terms_ru[go_id], levels = rev(terms_ru)))
if (nrow(go_chart)) {
  p_go <- ggplot(go_chart, aes(y = process)) +
    geom_segment(aes(x = expected, xend = n, yend = process), linewidth = 1.4, colour = "#B7C7D6") +
    geom_point(aes(x = expected), shape = 21, size = 4, stroke = 1, fill = "white", colour = muted) +
    geom_point(aes(x = n, colour = -log10(pmax(fdr, 1e-300))), size = 5.2) +
    geom_text(aes(x = n, label = n), nudge_y = .29, size = 4.7, colour = ink) +
    scale_colour_gradient(low = "#186CAA", high = "#BF3458", name = "−log₁₀(FDR)", labels = dec, guide = guide_colourbar(barwidth = grid::unit(6, "cm"))) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(.03,.07))) +
    labs(title = "Биологические процессы в группе с ожирением",
         subtitle = "Грипп A и контроль, DESeq2. Пустой круг — ожидаемое число генов, цветная точка — наблюдаемое.",
         x = "Число генов", y = NULL, caption = "Выбраны шесть категорий GO. Чем выше −log₁₀(FDR), тем меньше скорректированное p.") +
    theme(panel.grid.major.y = element_blank())
} else p_go <- empty_plot("Биологические процессы", "В результатах нет выбранных категорий GO.")
save_plot(p_go, "05_go")
ora <- ora |>
    mutate(fold_enrichment = if_else(expected > 0, n / expected, NA_real_))

ora_significant <- filter(ora, fdr < 0.05)
ora_summary <- ora |>
                  group_by(method, comparison) |>
    summarise(annotated_genes = first(annotated), tested_processes = n(),
              significant_processes = sum(fdr < 0.05), min_fdr = min(fdr), .groups = "drop")
ora_virus <- filter(ora, go_id == "GO:0051607")
output(ora, "ORA_all")
output(ora_significant, "ORA_significant")
output(ora_summary, "ORA_summary")
output(ora_virus, "ORA_virus")
print(ora_summary)
print(ora_virus)

if (any(ora$method == "deseq" & ora$go_id %in% names(terms_ru))) {
  comparison_go <- ora |>
    filter(method == "deseq", go_id %in% names(terms_ru)) |>
    mutate(process = factor(terms_ru[go_id], levels = rev(unname(terms_ru))),
           group = factor(comparison, levels = c("lean","obese"), labels = c("Без ожирения","С ожирением")))
  p_ora <- ggplot(comparison_go, aes(y = process)) +
    geom_segment(aes(x = expected, xend = n, yend = process), linewidth = 1.2, colour = "#A4B6CA") +
    geom_point(aes(x = expected), shape = 21, size = 4, stroke = 1, fill = "white", colour = muted) +
    geom_point(aes(x = n, colour = -log10(pmax(fdr, 1e-300))), size = 4.7) +
    geom_text(aes(x = n, label = n), nudge_y = .29, size = 4.6, colour = ink) +
    scale_colour_gradient(low = "#146BAC", high = "#BF2454", name = "−log₁₀(FDR)",
                          guide = guide_colourbar(barwidth = grid::unit(6,"cm"))) +
    scale_x_continuous(limits = c(0,NA), expand = expansion(mult = c(.06,.08))) +
    facet_wrap(vars(group), nrow = 1) +
    labs(title = "Обогащение процессов GO при гриппе A",
         subtitle = "DESeq2. Пустой круг — ожидаемое число генов, цветная точка — наблюдаемое.",
         x = "Число генов", y = NULL,
         caption = "Шесть выбранных категорий GO BP. Поправка Бенджамини — Хохберга внутри каждого сравнения.") +
    theme(panel.grid.major.y = element_blank())
} else p_ora <- empty_plot("Обогащение GO", "Нет выбранных категорий.")
save_plot(p_ora, "05_ORA")

go_top <- ora_significant |>
  filter(method == "deseq", comparison == "obese") |>
  slice_min(fdr, n = 15, with_ties = FALSE) |>
  mutate(process = reorder(str_wrap(term, width = 46), fold_enrichment))
if (nrow(go_top)) {
  p_dotplot <- ggplot(go_top, aes(fold_enrichment, process)) +
    geom_segment(aes(x = 0, xend = fold_enrichment, yend = process), colour = "#BECEDB", linewidth = .8) +
    geom_point(aes(size = n, colour = -log10(pmax(fdr, 1e-300)))) +
    scale_colour_gradient(low = "#146BAC", high = "#BF2454", name = "−log₁₀(FDR)", labels = dec) +
    scale_size_continuous(range = c(3,8), name = "Число генов") +
    scale_x_continuous(expand = expansion(mult = c(0,.08)), labels = dec) +
    labs(title = "Обогащённые процессы в группе с ожирением",
         subtitle = sprintf("DESeq2  /  GO Biological Process  /  Категорий на графике — %d. Порог FDR < 0,05.", nrow(go_top)),
         x = "Кратность обогащения", y = NULL) +
    theme(legend.position = "right", axis.text.y = element_text(size = 11),
          panel.grid.major.y = element_blank())
} else p_dotplot <- empty_plot("Обогащение GO", "Нет категорий с FDR < 0,05.")
save_plot(p_dotplot, "05_ORA_dotplot")


ids <- bp |> filter(go_id == "GO:0051607") |> pull(id)
m <- log_cpm[ids, ]
score <- meta |> mutate(value = colMeans(m - rowMeans(m)))
output(score, "virus_score")
model <- lm(value ~ physique * infection, data = score)
est <- coef(model)[4]
ci <- confint(model)[4, ]
prob <- coef(summary(model))[4, 4]
score |>
    group_by(physique, infection) |>
    summarise(
        n = n(), mean = mean(value), sd = sd(value)
    ) |>
    print()
print(c(estimate = unname(est), ci, p = unname(prob)))
p_score <- points_plot(score) +
  facet_wrap(vars(physique), labeller = as_labeller(labels)) +
  labs(title = "Экспрессия генов защиты от вируса",
       subtitle = chartr(".", ",", sprintf("GO:0051607    Взаимодействие   %.2f   •   95%% ДИ [%.2f; %.2f]   •   p = %.3g",
                              est, ci[1], ci[2], prob)),
       y = "Среднее отклонение, log₂ CPM")
save_plot(p_score, "06_score")

omit <- function(i) {
    reduced <- lm(value ~ physique * infection, data = score[-i, ])
    unname(coef(reduced)[4])
}
loo <- meta |> mutate(delta = map_dbl(seq_len(nrow(meta)), omit))
output(loo, "leave_one_out")
print(loo |> arrange(delta) |> slice(1, n()) |> select(sample_title, delta))
print(camera(
    v, list(virus = which(rownames(v) %in% ids)), design,
    contrast = contrasts[, "interaction"], inter.gene.cor = NA
))

pos <- read_tsv("07_henriksen/positions.tsv", show_col_types = FALSE) |>
    mutate(
        id = as.character(id), chr = factor(chr, c(1:18, "X", "Y")),
        mid = (start + end) / 2, bin = floor((mid - 1) / 5e6)
    ) |>
    filter(id %in% rownames(d))
stopifnot(!anyDuplicated(pos$id), !anyNA(pos$chr))
windows <- pos |> count(chr, bin, name = "size")
scan_genome <- function(data, key) {
    chosen <- semi_join(pos, data, by = "id")
    windows |>
        left_join(count(chosen, .data$chr, .data$bin), by = c("chr", "bin")) |>
        mutate(
            n = replace_na(.data$n, 0L), mapped = nrow(chosen),
            p = phyper(
                .data$n - 1, .data$size, nrow(pos) - .data$size,
                nrow(chosen), lower.tail = FALSE
            ),
            fdr = p.adjust(.data$p, "BH")
        )
}
scan_results <- selected |>
    group_by(method, comparison) |>
    group_modify(scan_genome) |>
    ungroup()
output(scan_results, "windows")
cat(nrow(pos), "генов с координатами,", nrow(windows), "окон\n")
scan_results |>
    group_by(method, comparison) |>
    summarise(
        mapped = first(mapped), min_fdr = min(fdr),
        hits = sum(fdr < 0.05)
    ) |>
    print()

offsets <- windows |>
    group_by(chr) |>
    summarise(span = max(bin) + 2) |>
    mutate(offset = cumsum(span) - span, label = offset + span / 2)
map_data <- scan_results |>
    filter(method == "deseq") |>
    left_join(offsets, by = "chr") |>
    mutate(
        x = offset + bin, parity = as.factor(as.integer(chr) %% 2),
        category = factor(comparison, levels = names(labels), labels = labels)
    )
map_data <- map_data |> mutate(strength = -log10(pmax(p, 1e-300)))
if (nrow(map_data)) {
  p_map <- ggplot(map_data, aes(x, strength)) +
    geom_vline(xintercept = offsets$offset - 1, colour = "#DFE7EF", linewidth = .4) +
    geom_segment(aes(xend = x, y = 0, yend = strength, colour = parity), linewidth = .55) +
    geom_point(aes(colour = parity), size = 1.35) +
    geom_point(data = filter(map_data, fdr < .05), colour = "#BD2558", size = 3) +
    scale_colour_manual(values = c("#177D89", "#54509E")) +
    scale_x_continuous(breaks = offsets$label, labels = offsets$chr,
                       guide = guide_axis(n.dodge = 2), expand = expansion(mult = .02)) +
    facet_wrap(vars(category), ncol = 1) +
    labs(title = "Распределение генов по хромосомам свиньи",
         subtitle = "Грипп A и контроль, DESeq2. Каждая точка соответствует участку длиной 5 млн пар оснований.",
         x = "Хромосома", y = "Обогащение, −log₁₀(p)",
         caption = "Цвета чередуются по хромосомам. Малиновые точки — участки с FDR < 0,05.") +
    theme(legend.position = "none", panel.grid.major.x = element_blank())
} else p_map <- empty_plot("Хромосомы", "Нет отобранных генов DESeq2 с координатами.")
save_plot(p_map, "07_genome")

disp <- apply(log_cpm, 1, sd)
chosen_ids <- head(names(sort(disp[is.finite(disp) & disp > 0], decreasing = TRUE)), 12)
if (length(chosen_ids)) {
  z <- t(scale(t(log_cpm[chosen_ids, , drop = FALSE])))
  key <- genes[match(chosen_ids, genes$id), ]
  zlab <- make.unique(gene_label(key$symbol, key$id))
  ordered <- meta |> arrange(group, animal)
  heat <- as_tibble(z, rownames = "id") |>
    pivot_longer(-id, names_to = "library_name", values_to = "zscore") |>
    left_join(meta, by = "library_name") |>
    mutate(gene = factor(id, levels = rev(chosen_ids), labels = rev(zlab)),
           sample = factor(animal, levels = ordered$animal))
  p_heat <- ggplot(heat, aes(sample, gene, fill = zscore)) +
    geom_tile(colour = "white", linewidth = .4) +
    facet_grid(. ~ group, scales = "free_x", space = "free_x",
      labeller = labeller(group = as_labeller(c(lean_mock = "Без ожирения\nКонтроль",
        lean_IAV = "Без ожирения\nГрипп A", obese_mock = "С ожирением\nКонтроль",
        obese_IAV = "С ожирением\nГрипп A")))) +
    scale_fill_gradient2(low = "#294D99", mid = "#F5F5EF", high = "#B42652",
      limits = c(-2.5, 2.5), oob = scales::squish, name = "Z-оценка") +
    labs(title = "Гены с наибольшей вариабельностью экспрессии",
      subtitle = "Каждый столбец — животное. Синий цвет означает экспрессию ниже среднего для гена, малиновый — выше.",
      x = "Номер животного", y = NULL,
      caption = "Отбор по дисперсии log₂ CPM, без проверки значимости. Цветовая шкала ограничена диапазоном от −2,5 до +2,5.") +
    theme(legend.position = "right", panel.grid = element_blank(),
          strip.text = element_text(size = 12), axis.text.x = element_text(angle = 60, hjust = 1, size = 12))
  save_plot(p_heat, "08_heatmap")
}

parts <- function(x, y, method) {
  tibble(method = method, set = c("Только без ожирения", "В обеих группах", "Только с ожирением"),
         count = c(sum(x & !y), sum(x & y), sum(!x & y)))
}
alt <- sensitivity |> filter(comparison != "interaction") |>
  select(id, comparison, deseq_hit) |> pivot_wider(names_from = comparison, values_from = deseq_hit)
overlap <- bind_rows(parts(both$hit_lean, both$hit_obese, "limma-voom"),
                     parts(alt$lean, alt$obese, "DESeq2")) |>
  mutate(set = factor(set, levels = rev(unique(set))), method = factor(method, c("limma-voom","DESeq2")))
output(overlap, "overlap")
p_overlap <- ggplot(overlap, aes(count, set, fill = set)) +
  geom_col(width = .56) +
  geom_text(aes(label = count), hjust = -.25, size = 5.5, fontface = "bold", colour = ink) +
  scale_fill_manual(values = c(colours[["obese"]], accent, colours[["lean"]])) +
  scale_x_continuous(expand = expansion(mult = c(0,.15)), breaks = scales::breaks_pretty(5)) +
  facet_wrap(vars(method), ncol = 1) +
  labs(title = "Пересечение списков генов зависит от метода",
       subtitle = "Грипп A и контроль в каждой группе. Пороги отбора — FDR < 0,05 и |log₂FC| ≥ log₂(1,5).",
       x = "Число генов", y = NULL,
       caption = "Попадание в один список ещё не доказывает различие ответов. Для этого нужен тест взаимодействия.") +
  theme(legend.position = "none", panel.grid.major.y = element_blank())
save_plot(p_overlap, "09_overlap")
output(tibble(estimate = unname(est), low = ci[1], high = ci[2], p = prob), "score_interaction")
writeLines(capture.output(sessionInfo()), file.path(res_dir,"session.txt"))
print(sessionInfo())
