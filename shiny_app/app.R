# NORMA (NORik of Muráň Microbiome Atlas) — interactive Shiny app: herd view, per-mare view, taxon search.
# Data: shiny_app/data/*.parquet (prepare_data.R) | Run: shiny::runApp("shiny_app")
suppressPackageStartupMessages({
  library(shiny); library(bslib); library(plotly); library(DT); library(arrow); library(dplyr); library(tidyr)
})
D <- function(f) as.data.frame(read_parquet(file.path("data", paste0(f, ".parquet"))))
smp <- D("samples"); fam <- D("family"); phy <- D("phylum"); pw <- D("pathway")
ft <- D("family_tests"); gt <- D("genus_tests"); pt <- D("pathway_tests"); pm <- D("pathway_main")
fam$family <- gsub("_", " ", fam$family)   # SILVA underscores, e.g. [Eubacterium] coprostanoligenes group
pt$description <- gsub("&alpha;", "α", gsub("&beta;", "β", gsub("&delta;", "δ", pt$description)))   # MetaCyc HTML entities
N_ASV <- if (file.exists("data/n_asv.txt")) as.numeric(readLines("data/n_asv.txt")) else NA
opt <- function(f) if (file.exists(file.path("data", paste0(f, ".parquet")))) D(f) else NULL
ST <- lapply(setNames(nm = c("diversity_beta_permanova", "diversity_alpha_tests", "rf_stability_summary",
                             "rf_baseline_single_variable", "rf_stability_roc", "rf_importance_mda",
                             "noise_stability_summary", "hopping_stability_summary", "age_associations",
                             "rf_site_age_summary", "diversity_sensitivity_no_dorsum", "site_level_summary")), opt)
EXPL <- as.numeric(readLines("data/pcoa_explained.txt"))
TAXA <- D("taxa_index"); TAXA_DS <- open_dataset("data/taxa.parquet")   # all ranks, phylum to species
TAXA$raw <- sub(".*; ", "", TAXA$lineage)
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
TAXA$norm <- norm(TAXA$name)
TAXA$norm_gen <- norm(sub(" .*", "", TAXA$name)); TAXA$epithet <- norm(sub("^\\S+\\s*", "", sub(" \\(.*", "", TAXA$name)))
# common short names; species that V3-V4 reads do not resolve point to the SILVA genus
ALIAS <- list(ecoli = "Escherichia-Shigella", escherichiacoli = "Escherichia-Shigella", shigella = "Escherichia-Shigella",
              staph = "Staphylococcus", strep = "Streptococcus", saureus = "Staphylococcus", cdiff = "Clostridioides",
              paeruginosa = "Pseudomonas", kpneumoniae = "Klebsiella", strepequi = "Streptococcus",
              sequi = "Streptococcus", rhodococcusequi = "Rhodococcus", requi = "Rhodococcus",
              propionibacterium = "Cutibacterium", pacnes = "Cutibacterium", cacnes = "Cutibacterium")
# taxa with 341F/805R primer mismatches in scripts/05b_primer_check.py (one type-strain sequence each):
# Methanobrevibacter smithii (Euryarchaeota), Methanosarcina mazei (Halobacterota), Cutibacterium acnes, Chlamydia psittaci
UNDER <- c(Euryarchaeota = "Euryarchaeota (Methanobrevibacter smithii; 1 mismatch to 341F)",
           Halobacterota = "Halobacterota (Methanosarcina mazei; 1 mismatch to 341F)",
           Cutibacterium = "Cutibacterium (C. acnes; 1 mismatch to 805R)", Chlamydia = "Chlamydia (C. psittaci; 2 mismatches to 341F)")
RANK_COL <- c(phylum = "#6c757d", class = "#8e44ad", order = "#2980b9", family = "#16a085", genus = "#d35400",
              species = "#c0392b")
EXAMPLES <- c("Deinococcus", "Staphylococcaceae", "Corynebacterium", "Macrococcus", "Clostridia", "Moraxellaceae")

# contacts on the home page (empty = not shown)
CONTACT <- list(GitHub = "https://github.com/vierocka", ORCID = "https://orcid.org/0000-0003-4581-4254",
                LinkedIn = "https://www.linkedin.com/in/viera-kovacova-35927877",
                `Project repository` = "https://github.com/vierocka/norik_muransky_microbiome")

ICON <- list(   # simple line icons (original), 96 px
  search = '<svg viewBox="0 0 96 96" width="96" height="96"><circle cx="40" cy="40" r="24" fill="#eaf3fb" stroke="#1f4e79" stroke-width="6"/><line x1="58" y1="58" x2="82" y2="82" stroke="#1f4e79" stroke-width="9" stroke-linecap="round"/><text x="40" y="47" font-size="18" text-anchor="middle" fill="#1f4e79" font-style="italic">E.c.</text></svg>',
  compare = '<svg viewBox="0 0 96 96" width="96" height="96"><line x1="10" y1="84" x2="88" y2="84" stroke="#555" stroke-width="3"/><rect x="18" y="40" width="22" height="44" rx="3" fill="#0072B2"/><rect x="56" y="18" width="22" height="66" rx="3" fill="#E69F00"/><circle cx="29" cy="30" r="4" fill="#0072B2"/><circle cx="67" cy="10" r="4" fill="#E69F00"/></svg>',
  mare = '<svg viewBox="0 0 96 96" width="96" height="96"><path d="M14,40 C16,30 24,20 30,14 L32,8 L35,14 C42,22 48,34 58,36 L76,36 C84,36 88,44 88,58 L84,58 C83,52 82,48 80,46 L80,62 L82,80 L76,80 L74,62 L70,56 L46,56 L42,64 L42,80 L36,80 L36,62 C30,52 26,44 22,46 L16,48 C12,46 12,43 14,40 Z" fill="#e3d3bf" stroke="#8a7560" stroke-width="2.5"/><circle cx="62" cy="62" r="20" fill="none" stroke="#1f4e79" stroke-width="5"/><line x1="76" y1="76" x2="90" y2="90" stroke="#1f4e79" stroke-width="7" stroke-linecap="round"/></svg>',
  contact = '<svg viewBox="0 0 96 96" width="96" height="96"><circle cx="48" cy="34" r="16" fill="#eaf3fb" stroke="#1f4e79" stroke-width="5"/><path d="M18,84 C20,62 34,54 48,54 C62,54 76,62 78,84 Z" fill="#eaf3fb" stroke="#1f4e79" stroke-width="5"/></svg>')

SITES <- c("Muzzle", "Left front pastern", "Ventral abdomen", "Udder", "Forehead", "Neck", "Pectoral area", "Dorsum")
GROUP <- setNames(rep(c("Ground contact", "Elevated"), each = 4), SITES)
GCOL <- c("Ground contact" = "#0072B2", "Elevated" = "#E69F00")   # as Fig. 2 and Fig. 4 of the manuscript
smp$site <- factor(smp$site, SITES); smp$mare <- factor(smp$mare, paste0("H", 1:12))
MARES <- levels(smp$mare)
mare_info <- smp %>% group_by(mare) %>% summarise(age = first(age), birth_year = first(birth_year), coat = first(coat), other = first(other_disease),
                                                  reads = sum(reads), shannon = mean(shannon), .groups = "drop")

# families: overall ranking and a fixed palette for stacked bars
fam_rank <- fam %>% group_by(family) %>% summarise(m = sum(pct) / nrow(smp), .groups = "drop") %>% arrange(-m)
TOP <- head(fam_rank$family, 12)
PAL <- setNames(c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
                  "#9C755F", "#79706E", "#86BCB6", "#D37295", "#CCCCCC"), c(TOP, "Other"))
fam_w <- fam %>% group_by(sample_id, family) %>% summarise(pct = sum(pct), .groups = "drop")
fam_choices <- fam_rank$family[fam_rank$m > 0.05]
pw_desc <- setNames(pt$description, pt$pathway)

# ---------------------------------------------------------------- mare drawing (original stylised side view)
HOT <- data.frame(site = SITES,
                  x = c(64, 204, 312, 407, 98, 158, 184, 320),
                  y = c(150, 371, 263, 274, 84, 140, 230, 150),
                  lx = c(40, 150, 300, 420, 58, 196, 128, 320),
                  ly = c(192, 404, 300, 304, 70, 104, 262, 124))
horse_svg <- function(vals, id, selected = NULL, lab = "", digits = 1) {
  rng <- range(vals, na.rm = TRUE); if (diff(rng) == 0) rng <- rng + c(-1, 1)
  pal <- hcl.colors(101, "YlGnBu", rev = TRUE)
  col <- function(v) if (is.na(v)) "#eeeeee" else pal[1 + round(100 * (v - rng[1]) / diff(rng))]
  spots <- paste(vapply(seq_len(nrow(HOT)), function(i) {
    s <- HOT$site[i]; v <- vals[[s]]; sel <- identical(s, selected)
    sprintf(paste0('<g class="hot" onclick="Shiny.setInputValue(\'%s\', \'%s\', {priority: \'event\'})">',
                   '<title>%s: %s</title><circle cx="%d" cy="%d" r="%d" fill="%s" stroke="%s" stroke-width="%d"/>',
                   '<text x="%d" y="%d" text-anchor="middle" font-size="13" fill="#333">%s</text></g>'),
            id, s, s, formatC(v, format = "f", digits = digits), HOT$x[i], HOT$y[i], if (sel) 17 else 13, col(v),
            GCOL[GROUP[[s]]], if (sel) 5 else 3, HOT$lx[i], HOT$ly[i], s)
  }, ""), collapse = "")
  grad <- paste(sprintf('<stop offset="%d%%" stop-color="%s"/>', seq(0, 100, 10), pal[seq(1, 101, 10)]), collapse = "")
  HTML(paste0(
    '<svg viewBox="0 0 560 420" style="width:100%;max-width:640px" xmlns="http://www.w3.org/2000/svg">',
    '<style>.hot{cursor:pointer}.hot:hover circle{stroke-width:6}</style>',
    '<defs><linearGradient id="lg', id, '">', grad, '</linearGradient></defs>',
    # far-side legs (behind the body)
    '<path d="M222,262 L230,312 L232,352 L236,370 L230,386 L252,386 L252,370 L250,350 L250,312 L244,262 Z" fill="#cdb9a2"/>',
    '<path d="M420,262 L422,304 L424,352 L422,386 L444,386 L442,354 L444,310 L440,262 Z" fill="#cdb9a2"/>',
    # tail
    '<path d="M478,160 C500,180 506,230 500,300 C498,312 492,312 490,300 C492,250 488,200 470,172 Z" fill="#6b5844"/>',
    # body outline (original stylised mare, facing left)
    '<path d="M58,140 C56,150 58,160 66,163 L84,165 C100,160 114,140 124,122 ',
    'C140,150 160,190 176,214 C184,230 188,245 190,258 ',
    'L194,312 L194,352 L199,372 L190,386 L214,386 L214,372 L212,350 L214,312 L222,266 ',
    'L390,264 C396,278 414,278 420,262 ',
    'L428,266 L440,300 L446,330 L448,360 L446,386 L472,386 L468,360 L472,320 L470,290 ',
    'C476,262 484,230 484,200 C484,182 480,168 470,156 ',
    'C440,140 400,146 330,150 C280,154 240,150 212,136 ',
    'C180,110 152,74 132,52 L128,30 L120,48 L112,34 L110,54 ',
    'C98,72 76,108 58,140 Z" fill="#e3d3bf" stroke="#8a7560" stroke-width="2"/>',
    # mane
    '<path d="M132,54 C152,76 178,108 210,134" fill="none" stroke="#6b5844" stroke-width="7" stroke-linecap="round"/>',
    '<circle cx="96" cy="90" r="0" fill="none"/>',
    '<ellipse cx="88" cy="96" rx="4" ry="3" fill="#5a4a3a"/>',
    spots,
    '<rect x="330" y="20" width="180" height="10" fill="url(#lg', id, ')"/>',
    sprintf('<text x="330" y="45" font-size="12">%s</text><text x="510" y="45" font-size="12" text-anchor="end">%s</text>',
            formatC(rng[1], format = "f", digits = digits), formatC(rng[2], format = "f", digits = digits)),
    sprintf('<text x="420" y="14" font-size="12" text-anchor="middle">%s</text>', htmltools::htmlEscape(lab)),
    '<circle cx="40" cy="20" r="7" fill="white" stroke="#0072B2" stroke-width="3"/><text x="52" y="24" font-size="12">ground contact</text>',
    '<circle cx="40" cy="42" r="7" fill="white" stroke="#E69F00" stroke-width="3"/><text x="52" y="46" font-size="12">elevated</text>',
    '</svg>'))
}

# ---------------------------------------------------------------- helpers
metric_values <- function(metric, family, rows = smp) {
  if (metric == "Shannon index") return(setNames(rows$shannon, rows$sample_id))
  if (metric == "Observed ASVs") return(setNames(rows$observed_asv, rows$sample_id))
  v <- fam_w %>% filter(family == !!family) %>% select(sample_id, pct)
  setNames(coalesce(v$pct[match(rows$sample_id, v$sample_id)], 0), rows$sample_id)
}
metric_label <- function(metric, family) if (metric == "Family (%)") paste0(family, " (%)") else metric
stack_df <- function(ids) {
  fam_w %>% filter(sample_id %in% ids) %>% mutate(family = ifelse(family %in% TOP, family, "Other")) %>%
    group_by(sample_id, family) %>% summarise(pct = sum(pct), .groups = "drop") %>%
    left_join(smp %>% select(sample_id, mare, site), by = "sample_id") %>%
    mutate(family = factor(family, c(TOP, "Other")))
}
stack_plot <- function(d, x) {
  plot_ly(d, x = d[[x]], y = ~pct, color = ~family, colors = PAL, type = "bar",
          text = ~paste0(family, ": ", round(pct, 2), "%"), hoverinfo = "text") %>%
    layout(barmode = "stack", xaxis = list(title = ""), yaxis = list(title = "Relative abundance (%)"),
           legend = list(font = list(size = 10)))
}
dt <- function(d, options = list(pageLength = 10, scrollX = TRUE, dom = "Bfrtip", buttons = c("copy", "csv", "excel")), ...)
  datatable(d, rownames = FALSE, extensions = "Buttons", options = options, ...)
round_df <- function(d) { for (c in names(d)) if (is.numeric(d[[c]])) d[[c]] <- signif(d[[c]], 3); d }

# comparison tables (x = log2 fold change elevated / ground contact)
CMP <- list(
  Families = ft %>% transmute(name = gsub("_", " ", family), group = class, log2FC = -log2FC_GCtS_over_EtS,
                              mean_ground = mean_GCtS_pct, mean_elevated = mean_EtS_pct, paired_p_adj, aldex_p_adj = aldex_wi_p_adj,
                              deseq2_p_adj, mares_ground_higher = mares_GCtS_higher, consensus = consensus_sig == "TRUE",
                              primary = primary_sig == "TRUE", stable = stable_all_variants %in% c(TRUE, "TRUE")),
  Genera = gt %>% transmute(name = gsub("_", " ", genus), group = family, log2FC = -log2FC_GCtS_over_EtS,
                            mean_ground = mean_GCtS_pct, mean_elevated = mean_EtS_pct, paired_p_adj, aldex_p_adj = aldex_wi_p_adj,
                            deseq2_p_adj, mares_ground_higher = mares_GCtS_higher, consensus = consensus_sig == "TRUE",
                              primary = primary_sig == "TRUE", stable = FALSE),
  Pathways = pt %>% transmute(name = pathway, group = description, log2FC = log2FC_EtS_over_GCtS,
                              mean_ground = mean_GCtS_pct, mean_elevated = mean_EtS_pct, paired_p_adj, aldex_p_adj = aldex_wi_p_adj,
                              deseq2_p_adj, mares_ground_higher = 12 - mares_EtS_higher, consensus = consensus_sig == "TRUE",
                              primary = primary_sig == "TRUE", stable = FALSE))
STABLE_LAB <- "Stable (concordant with all ALDEx2 variants)"; CONC_LAB <- "Concordant set (paired test + ALDEx2 + DESeq2)"
SIG_COLS <- setNames(c("#bbbbbb", "#7fa7c9", "#1f4e79", "#E69F00"), c("Not significant", "Paired test, not concordant", CONC_LAB, STABLE_LAB))

# ---------------------------------------------------------------- UI
metric_inputs <- function(id) tagList(
  radioButtons(paste0(id, "_metric"), NULL, c("Shannon index", "Observed ASVs", "Family (%)")),
  conditionalPanel(sprintf("input.%s_metric == 'Family (%%)'", id),
                   selectizeInput(paste0(id, "_family"), NULL, fam_choices, selected = "Deinococcaceae")))

ui <- page_navbar(id = "nav", fillable = FALSE,
  title = "NORMA", window_title = "NORMA · Norik of Muráň Microbiome Atlas", theme = bs_theme(version = 5, bootswatch = "flatly"),
  header = tags$head(tags$style(HTML("
    body{padding-bottom:56px}
    .home-hero{text-align:center;padding:30px 0 10px}
    .home-title{font-size:40px;font-weight:800;color:#1a3a5c;margin:0;letter-spacing:.06em}
    .home-sub{font-size:20px;color:#2980b9;margin:0 0 10px}
    .home-tagline{color:#555;font-size:17px;max-width:660px;margin:0 auto 26px}
    .home-primary{display:flex;justify-content:center;gap:20px;flex-wrap:wrap}
    .home-card{display:flex;flex-direction:column;align-items:center;width:220px;padding:22px 14px 18px;background:#fff;
      border:1px solid #d0dce8;border-radius:10px;color:#1a3a5c;cursor:pointer;box-shadow:0 2px 6px rgba(0,0,0,.07);
      transition:box-shadow .18s,transform .18s,border-color .18s}
    .home-card:hover{box-shadow:0 6px 18px rgba(0,0,0,.13);transform:translateY(-3px);border-color:#2980b9}
    .home-card svg{margin-bottom:12px}.home-card-label{font-weight:700;font-size:19px;margin-bottom:4px}
    .home-card-sub{color:#888;font-size:14px;text-align:center}
    .home-stats{display:flex;justify-content:center;gap:40px;flex-wrap:wrap;margin:30px auto 6px;padding:14px 28px;
      background:#f0f6ff;border-radius:10px;max-width:860px}
    .home-stat{display:flex;flex-direction:column;align-items:center}
    .home-stat-n{font-size:22px;font-weight:700;color:#1a3a5c}
    .home-stat-label{font-size:12px;color:#666;text-transform:uppercase;letter-spacing:.04em}
    .bottom-fixed{position:fixed;bottom:0;left:0;width:100%;background:#f8f8f8;border-top:1px solid #ddd;z-index:1000;
      display:flex;font-size:15px}
    .bottom-fixed a{flex:1;text-align:center;padding:10px 0;text-decoration:none;color:#337ab7;cursor:pointer}
    .bottom-fixed a:first-child{border-right:1px solid #ddd}.bottom-fixed a:hover{color:#23527c;background:#f0f0f0}
    .contact-link{display:block;font-size:17px;margin:8px 0}"))),
  footer = div(class = "bottom-fixed",
    tags$a(onclick = "Shiny.setInputValue('go', 'Home', {priority: 'event'})", HTML("&#8962;"), " Home"),
    tags$a(onclick = "Shiny.setInputValue('back', Math.random())", HTML("&larr;"), " Return")),
  nav_panel("Home",
    div(class = "home-hero",
      div(class = "home-title", "NORMA"),
      div(class = "home-sub", "NORik of Muráň Microbiome Atlas"),
      div(class = "home-tagline", "Skin microbiota of 12 healthy broodmares at eight body sites (16S rRNA gene V3–V4): taxa, ",
          "body-site comparisons and predicted functions (QIIME 2, PICRUSt2)."),
      div(class = "home-primary",
        lapply(list(c("Search", "search", "Search", "Find a family, genus or species."),
                    c("Body map", "compare", "Comparisons", "Herd view: body sites, ground vs elevated, statistics."),
                    c("Per mare", "mare", "Samples", "Zoom in on one mare and her eight sites."),
                    c("contacts", "contact", "Contacts", "GitHub, ORCID, LinkedIn, project repository.")), function(x)
          div(class = "home-card", onclick = sprintf("Shiny.setInputValue('go', '%s', {priority: 'event'})", x[1]),
              HTML(ICON[[x[2]]]), span(class = "home-card-label", x[3]), span(class = "home-card-sub", x[4])))),
      uiOutput("home_stats"))),
  nav_panel("Body map",
    layout_sidebar(sidebar = sidebar(width = 230, metric_inputs("g"), helpText("Click a body site. Observed ASVs: rarefied to 4,223 reads; four udder swabs with fewer reads have no value.")),
      layout_columns(col_widths = c(6, 6),
        card(card_header(textOutput("g_title")), uiOutput("g_horse")),
        card(card_header("All sites"), plotlyOutput("g_box", height = 330))),
      layout_columns(col_widths = c(7, 5),
        card(card_header(textOutput("g_site_title")), plotlyOutput("g_stack", height = 330)),
        card(card_header("Families at this site vs other sites"), DTOutput("g_tab"))))),
  nav_panel("Ground vs elevated",
    navset_card_tab(id = "cmp_tab",
      nav_panel("Families", value = "Families"), nav_panel("Genera", value = "Genera"),
      nav_panel("Pathways", value = "Pathways"),
      footer = tagList(
        layout_columns(col_widths = c(6, 6),
          plotlyOutput("c_volcano", height = 380),
          plotlyOutput("c_detail", height = 380)),
        DTOutput("c_tab")))),
  nav_panel("Per mare",
    layout_sidebar(sidebar = sidebar(width = 230,
        radioButtons("mare", NULL, setNames(MARES, paste0(MARES, " (", mare_info$age, " y)"))), metric_inputs("m")),
      layout_columns(col_widths = c(3, 3, 3, 3), fill = FALSE,
        value_box("Age", textOutput("m_age")), value_box("Born", textOutput("m_born")),
        value_box("Reads (sum of 8 swabs)", textOutput("m_reads")), value_box("Mean Shannon", textOutput("m_sh"))),
      layout_columns(col_widths = c(5, 7),
        card(card_header(textOutput("m_coat")), uiOutput("m_horse")),
        card(card_header("Composition by body site"), plotlyOutput("m_stack", height = 360))),
      layout_columns(col_widths = c(6, 6),
        card(card_header("This mare vs the herd"), plotlyOutput("m_vs", height = 320)),
        card(card_header(textOutput("m_site_title")), DTOutput("m_tab"))))),
  nav_panel("Search",
    tags$style(HTML("
      .s-hero{max-width:640px;margin:18px auto 6px;text-align:center}
      .s-hero .form-control{border-radius:24px;padding:10px 20px;font-size:17px;box-shadow:0 1px 6px rgba(32,33,36,.18)}
      .s-ex{color:#888;font-size:12px;margin-bottom:10px}.s-ex a{cursor:pointer;margin:0 4px}
      .s-res{padding:7px 4px;border-bottom:1px solid #eee;cursor:pointer}.s-res:hover{background:#f6f8fa}
      .s-res.sel{background:#eef5fb}.s-name{font-size:16px;color:#1a0dab}.s-lin{font-size:12px;color:#5f6368}
      .s-meta{font-size:12px;color:#444}.s-badge{font-size:10px;color:#fff;border-radius:8px;padding:1px 7px;margin-left:6px}")),
    div(class = "s-hero",
        textInput("q", NULL, placeholder = "family, genus or species, e.g. Deinococcus", width = "100%"),
        div(class = "s-ex", "Try:", lapply(EXAMPLES, function(e)
          tags$a(e, onclick = sprintf("Shiny.setInputValue('q_ex', '%s', {priority: 'event'})", e))))),
    layout_columns(col_widths = c(4, 8),
      card(card_header(textOutput("q_n")), uiOutput("q_res"), max_height = "760px"),
      uiOutput("q_detail"))),
  nav_panel("Statistics",
    layout_columns(col_widths = c(6, 6),
      card(card_header("Community composition (PCoA, Bray–Curtis)"),
           selectInput("pc_col", NULL, c("site", "group", "mare", "age"), width = "160px"),
           plotlyOutput("s_pcoa", height = 380)),
      card(card_header("PERMANOVA"), DTOutput("s_perm"))),
    layout_columns(col_widths = c(4, 4, 4),
      card(card_header("Site group from one family vs random forest"), plotlyOutput("s_base", height = 320)),
      card(card_header("ROC, random forest (leave-one-horse-out)"), plotlyOutput("s_roc", height = 320)),
      card(card_header("Stability to noise and index swapping"), plotlyOutput("s_stab", height = 320))),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Alpha diversity tests"), DTOutput("s_alpha")),
      card(card_header("Age"), DTOutput("s_age"))),
    helpText("GCtS, ground-contact sites (muzzle, left front pastern, ventral abdomen, udder); EtS, elevated sites ",
             "(forehead, neck, pectoral area, dorsum). Values are taken from the result tables of the analysis (Additional file 1 of the article; results/tables/ in the code repository).")),
  nav_spacer(),
  nav_item(tags$small("12 mares × 8 sites · 16S V3–V4 · QIIME 2 / PICRUSt2"))
)

# ---------------------------------------------------------------- server
server <- function(input, output, session) {
  # ---- navigation: home cards, bottom bar (Home / Return = previous tab)
  hist_ <- reactiveVal("Home"); going_back <- reactiveVal(FALSE)
  observeEvent(input$nav, {
    if (going_back()) { going_back(FALSE); return() }
    h <- hist_(); if (tail(h, 1) != input$nav) hist_(c(h, input$nav))
  })
  observeEvent(input$back, { h <- hist_(); if (length(h) > 1) { h <- head(h, -1); hist_(h); going_back(TRUE)
    nav_select("nav", tail(h, 1)) } })
  observeEvent(input$go, {
    if (input$go == "contacts") {
      links <- CONTACT[nzchar(unlist(CONTACT))]
      showModal(modalDialog(title = "Contacts", easyClose = TRUE, footer = modalButton("Close"),
        lapply(names(links), function(n) tags$a(class = "contact-link", href = links[[n]], target = "_blank", n, " — ", links[[n]]))))
    } else nav_select("nav", input$go)
  })
  output$home_stats <- renderUI({
    st <- c(Mares = 12, Swabs = nrow(smp), `Body sites` = 8, ASVs = N_ASV,
            `SILVA families` = sum(TAXA$rank == "family"), `SILVA genera` = sum(TAXA$rank == "genus"),
            `Pathways (≥10% of swabs)` = nrow(pt))
    div(class = "home-stats", lapply(names(st), function(n) div(class = "home-stat",
      span(class = "home-stat-n", format(st[[n]], big.mark = " ")), span(class = "home-stat-label", n))))
  })

  g_site <- reactiveVal("Dorsum"); m_site <- reactiveVal("Dorsum")
  observeEvent(input$g_click, g_site(input$g_click)); observeEvent(input$m_click, m_site(input$m_click))

  # ---- body map (herd)
  g_vals <- reactive({ v <- metric_values(input$g_metric, input$g_family)
    tapply(v[smp$sample_id], smp$site, mean, na.rm = TRUE) })   # observed ASVs: 4 udder swabs < 4,223 reads have no value
  output$g_title <- renderText(paste("Mean per site:", metric_label(input$g_metric, input$g_family)))
  output$g_horse <- renderUI(horse_svg(as.list(g_vals()), "g_click", g_site(), metric_label(input$g_metric, input$g_family),
                                       digits = if (input$g_metric == "Observed ASVs") 0 else 2))
  output$g_box <- renderPlotly({
    d <- smp %>% mutate(v = metric_values(input$g_metric, input$g_family)[sample_id], sel = site == g_site())
    plot_ly(d, x = ~site, y = ~v, color = ~group, colors = GCOL, type = "box", boxpoints = "all", jitter = 0.4,
            pointpos = 0, text = ~paste0(mare, ", ", site, ": ", round(v, 2)), hoverinfo = "text") %>%
      layout(xaxis = list(title = "", categoryorder = "array", categoryarray = SITES),
             yaxis = list(title = metric_label(input$g_metric, input$g_family)), showlegend = FALSE)
  })
  output$g_site_title <- renderText(paste0(g_site(), " — 12 mares"))
  output$g_stack <- renderPlotly(stack_plot(stack_df(smp$sample_id[smp$site == g_site()]), "mare"))
  output$g_tab <- renderDT({
    ins <- smp$sample_id[smp$site == g_site()]
    d <- fam_w %>% group_by(family) %>%
      summarise(at_site = sum(pct[sample_id %in% ins]) / 12, other_sites = sum(pct[!sample_id %in% ins]) / 84,
                mares_present = n_distinct(sample_id[sample_id %in% ins & pct > 0]), .groups = "drop") %>%
      filter(at_site > 0.05) %>% arrange(-at_site) %>% mutate(log2_ratio = log2((at_site + 0.01) / (other_sites + 0.01)))
    dt(round_df(d), colnames = c("Family", "Mean % here", "Mean % other sites", "Mares", "log2 ratio"))
  })

  # ---- ground vs elevated
  cmp <- reactive(CMP[[req(input$cmp_tab)]])
  output$c_volcano <- renderPlotly({
    d <- cmp() %>% mutate(y = -log10(pmax(paired_p_adj, 1e-30)),
                          col = droplevels(factor(ifelse(stable, STABLE_LAB, ifelse(consensus, CONC_LAB,
                                              ifelse(primary, "Paired test, not concordant", "Not significant"))), levels = names(SIG_COLS))))
    plot_ly(d, x = ~log2FC, y = ~y, color = ~col, colors = SIG_COLS[levels(d$col)], key = ~name, source = "volc",
            type = "scatter", mode = "markers", marker = list(size = 8, opacity = 0.75),
            text = ~paste0(name, if (input$cmp_tab == "Pathways") paste0("<br>", group) else "",
                           "<br>log2(elevated/ground) ", round(log2FC, 2), "<br>paired adj. P ", signif(paired_p_adj, 2)),
            hoverinfo = "text") %>%
      layout(xaxis = list(title = "log2 fold change (elevated / ground contact)", zeroline = TRUE),
             yaxis = list(title = "−log10 adj. P (mare-level paired test)"), legend = list(orientation = "h", y = -0.2)) %>%
      event_register("plotly_click")
  })
  c_pick <- reactive({
    e <- event_data("plotly_click", source = "volc")
    if (!is.null(e$key) && e$key %in% cmp()$name) e$key else cmp() %>% filter(consensus) %>% arrange(paired_p_adj) %>% pull(name) %>% first()
  })
  output$c_detail <- renderPlotly({
    nm <- c_pick(); tab <- input$cmp_tab
    if (tab == "Genera") {
      r <- cmp() %>% filter(name == nm)
      return(plot_ly(x = c("Ground contact", "Elevated"), y = c(r$mean_ground, r$mean_elevated), type = "bar",
                     marker = list(color = GCOL)) %>% layout(title = list(text = nm, font = list(size = 13)),
                                                             yaxis = list(title = "Mean relative abundance (%)")))
    }
    v <- if (tab == "Families") fam_w %>% filter(gsub("_", " ", family) == nm) %>% select(sample_id, pct) else
      pw %>% filter(pathway == nm) %>% select(sample_id, pct)
    d <- smp %>% left_join(v, by = "sample_id") %>% mutate(pct = coalesce(pct, 0))
    pm_ <- d %>% group_by(mare, group) %>% summarise(pct = mean(pct), .groups = "drop") %>%
      mutate(group = factor(group, names(GCOL)))
    p1 <- plot_ly(pm_, x = ~group, y = ~pct, split = ~mare, type = "scatter", mode = "lines+markers",
                  line = list(color = "#9aa5b1"), marker = list(color = "#1f4e79"), showlegend = FALSE,
                  text = ~paste0(mare, ": ", signif(pct, 3), "%"), hoverinfo = "text")
    p2 <- plot_ly(d, x = ~site, y = ~pct, color = ~group, colors = GCOL, type = "box", boxpoints = "all",
                  pointpos = 0, jitter = 0.4, showlegend = FALSE, text = ~paste0(mare, ": ", signif(pct, 3), "%"),
                  hoverinfo = "text")
    subplot(p1, p2, widths = c(0.3, 0.7), titleY = TRUE) %>%
      layout(title = list(text = if (tab == "Pathways") paste0(nm, " — ", pw_desc[[nm]]) else nm, font = list(size = 13)),
             yaxis = list(title = "Relative abundance (%)"),
             xaxis2 = list(categoryorder = "array", categoryarray = SITES))
  })
  output$c_tab <- renderDT(dt(round_df(cmp() %>% arrange(!stable, !consensus, !primary, paired_p_adj) %>%
                                         { if (input$cmp_tab == "Families") . else select(., -stable) }),
                              colnames = c("Name", if (input$cmp_tab == "Pathways") "Description" else
                                if (input$cmp_tab == "Genera") "Family" else "Class", "log2FC (elev./ground)",
                                "Mean % ground", "Mean % elevated", "Paired adj. P", "ALDEx2 adj. P", "DESeq2 adj. P",
                                "Mares higher at ground", "Concordant set", "Paired test",
                                if (input$cmp_tab == "Families") "Stable (all ALDEx2 variants)")))

  # ---- per mare
  mi <- reactive(mare_info %>% filter(mare == input$mare))
  output$m_age <- renderText(paste(mi()$age, "years")); output$m_born <- renderText(mi()$birth_year)
  output$m_reads <- renderText(format(mi()$reads, big.mark = " ")); output$m_sh <- renderText(round(mi()$shannon, 2))
  output$m_coat <- renderText(paste0(input$mare, " · ", mi()$coat, " (farm record)", if (mi()$other != "none") paste0(" · ", mi()$other) else ""))
  m_rows <- reactive(smp %>% filter(mare == input$mare))
  output$m_horse <- renderUI({
    r <- m_rows(); v <- metric_values(input$m_metric, input$m_family, r)
    horse_svg(as.list(setNames(v, as.character(r$site))), "m_click", m_site(), metric_label(input$m_metric, input$m_family),
              digits = if (input$m_metric == "Observed ASVs") 0 else 2)
  })
  output$m_stack <- renderPlotly(stack_plot(stack_df(m_rows()$sample_id) %>% mutate(site = factor(site, SITES)), "site"))
  output$m_vs <- renderPlotly({
    d <- smp %>% mutate(v = metric_values(input$m_metric, input$m_family)[sample_id])
    me <- d %>% filter(mare == input$mare)
    plot_ly(d, x = ~site, y = ~v, type = "box", color = I("#b8c4ce"), name = "herd", boxpoints = FALSE) %>%
      add_trace(data = me, x = ~site, y = ~v, type = "scatter", mode = "markers+lines", name = input$mare,
                marker = list(size = 10, color = "#d35400"), line = list(color = "#d35400"), inherit = FALSE) %>%
      layout(xaxis = list(title = "", categoryorder = "array", categoryarray = SITES),
             yaxis = list(title = metric_label(input$m_metric, input$m_family)), legend = list(orientation = "h"))
  })
  output$m_site_title <- renderText(paste0(input$mare, " · ", m_site(), ": families vs herd mean at this site"))
  output$m_tab <- renderDT({
    sid <- smp$sample_id[smp$mare == input$mare & smp$site == m_site()]
    herd <- smp$sample_id[smp$site == m_site()]
    d <- fam_w %>% filter(sample_id %in% herd) %>% group_by(family) %>%
      summarise(this_mare = sum(pct[sample_id %in% sid]), herd_mean = sum(pct) / 12, .groups = "drop") %>%
      filter(this_mare > 0.05 | herd_mean > 0.5) %>% arrange(-this_mare)
    dt(round_df(d), colnames = c("Family", "This mare (%)", "Herd mean (%)"))
  })

  # ---- search (all ranks; words must all occur in the name or lineage; exact and prefix matches first)
  observeEvent(input$q_ex, updateTextInput(session, "q", value = input$q_ex))
  observeEvent(session$clientData$url_search, {            # link: ?q=Deinococcus opens the search
    q <- parseQueryString(session$clientData$url_search)$q
    if (!is.null(q)) { updateTextInput(session, "q", value = q); nav_select("nav", "Search") }
  }, once = TRUE)
  q_d <- debounce(reactive(trimws(input$q)), 300)
  q_hits <- reactive({
    q <- q_d(); if (nchar(q) < 2) return(TAXA[0, ])
    ql <- tolower(q); qn <- norm(q)
    words <- strsplit(ql, "\\s+")[[1]]
    hay <- tolower(paste(TAXA$name, TAXA$lineage, TAXA$rank))
    hit_words <- Reduce(`&`, lapply(words, function(w) grepl(w, hay, fixed = TRUE)))
    hit_norm <- nchar(qn) >= 3 & grepl(qn, TAXA$norm, fixed = TRUE)
    ab <- regmatches(ql, regexec("^([a-z])\\.?\\s*([a-z]{2,})$", ql))[[1]]       # E. coli, E coli, Ecoli, S.aureus
    hit_abbr <- if (length(ab)) TAXA$rank == "species" & startsWith(TAXA$norm_gen, ab[2]) &
      startsWith(TAXA$epithet, ab[3]) else FALSE
    al <- ALIAS[[qn]]; hit_alias <- if (!is.null(al)) TAXA$raw == al else FALSE
    h <- TAXA[hit_words | hit_norm | hit_abbr | hit_alias, ]; nm <- norm(h$raw)
    h$score <- ifelse(nm == qn | (!is.null(al) & h$raw %in% al), 0,
               ifelse(h$id %in% TAXA$id[hit_abbr] & h$epithet == if (length(ab)) ab[3] else "", 0,
               ifelse(startsWith(nm, qn), 1, ifelse(grepl(qn, norm(h$name), fixed = TRUE), 2, 3))))
    h <- h[order(h$score, -h$mean_pct), ]
    attr(h, "alias") <- if (!is.null(al)) al
    h
  })
  q_sel <- reactiveVal(NULL)
  observeEvent(q_hits(), q_sel(if (nrow(q_hits())) q_hits()$id[1] else NULL))
  observeEvent(input$q_pick, q_sel(input$q_pick))
  output$q_n <- renderText({ n <- nrow(q_hits()); if (nchar(q_d()) < 2) "Results" else
    paste0(n, " result", if (n != 1) "s", if (n > 40) " (first 40 shown)" else "") })
  output$q_res <- renderUI({
    h <- head(q_hits(), 40); if (!nrow(h)) return(if (nchar(q_d()) >= 2) tags$p(class = "text-muted", "No taxon found."))
    tagList(lapply(seq_len(nrow(h)), function(i) div(
      class = paste("s-res", if (identical(h$id[i], q_sel())) "sel"),
      onclick = sprintf("Shiny.setInputValue('q_pick', %s, {priority: 'event'})", jsonlite::toJSON(h$id[i], auto_unbox = TRUE)),
      div(span(class = "s-name", h$name[i]), span(class = "s-badge", style = paste0("background:", RANK_COL[[h$rank[i]]]), h$rank[i])),
      div(class = "s-lin", h$lineage[i]),
      div(class = "s-meta", sprintf("%d/96 swabs · %d/12 mares · mean %s%%", h$n_swabs[i], h$n_mares[i],
                                    formatC(h$mean_pct[i], format = "g", digits = 2))))))
  })
  q_tax <- reactive({ req(q_sel()); TAXA[TAXA$id == q_sel(), ] })
  q_ab <- reactive({
    id_ <- req(q_sel()); v <- TAXA_DS %>% filter(id == id_) %>% collect()
    smp %>% select(sample_id, mare, site, group) %>% left_join(v %>% select(sample_id, pct), by = "sample_id") %>%
      mutate(pct = coalesce(pct, 0))
  })
  q_sig <- reactive({            # significant ground vs elevated results for this taxon and the taxa below/above it
    t <- q_tax(); lin <- t$lineage
    fam_ids <- TAXA[TAXA$rank == "family" & (startsWith(TAXA$lineage, lin) | startsWith(lin, TAXA$lineage)), ]
    gen_ids <- TAXA[TAXA$rank == "genus" & (startsWith(TAXA$lineage, lin) | startsWith(lin, TAXA$lineage)), ]
    sig <- function(d) d[d$primary_sig %in% c(TRUE, "TRUE"), ]
    sp <- function(x) gsub("_", " ", x)
    fam_keys <- ifelse(fam_ids$raw == "uncultured", fam_ids$name, fam_ids$raw)      # e.g. "Gaiellales (uncultured family)"
    below <- c(t$raw, TAXA$raw[TAXA$rank %in% c("class", "order") & startsWith(TAXA$lineage, paste0(lin, "; "))])
    un <- grepl(" \\(family unassigned\\)$", ft$family) &                         # e.g. "Bacilli (family unassigned)"
      sub(" \\(family unassigned\\)$", "", ft$family) %in% below & t$rank %in% c("phylum", "class", "order")
    f_ <- sig(ft[sp(ft$family) %in% fam_keys | un, ])
    g_ <- sig(if (t$rank %in% c("genus", "species")) gt[sp(sub(".*: ", "", gt$genus)) %in% gen_ids$raw &
                                                       sp(gt$family) %in% c(fam_keys, sp(fam_ids$raw)), ] else
              gt[sp(gt$family) %in% fam_keys, ])                                    # all tested genera of these families
    bind_rows(
      if (nrow(f_)) tibble(level = "family", taxon = sp(f_$family), mean_ground = f_$mean_GCtS_pct, mean_elevated = f_$mean_EtS_pct,
                           higher_at = ifelse(f_$higher_at == "GCtS", "ground contact", "elevated"),
                           mares = ifelse(f_$higher_at == "GCtS", f_$mares_GCtS_higher, 12 - f_$mares_GCtS_higher),
                           paired_p_adj = f_$paired_p_adj, aldex2_p_adj = f_$aldex_wi_p_adj, deseq2_p_adj = f_$deseq2_p_adj,
                           concordant = ifelse(f_$consensus_sig %in% c(TRUE, "TRUE"), "yes", "no"),
                           stable = ifelse(f_$stable_all_variants %in% c(TRUE, "TRUE"), "yes", "no")),
      if (nrow(g_)) tibble(level = "genus", taxon = sp(g_$genus), mean_ground = g_$mean_GCtS_pct, mean_elevated = g_$mean_EtS_pct,
                           higher_at = ifelse(g_$higher_at == "GCtS", "ground contact", "elevated"),
                           mares = ifelse(g_$higher_at == "GCtS", g_$mares_GCtS_higher, 12 - g_$mares_GCtS_higher),
                           paired_p_adj = g_$paired_p_adj, aldex2_p_adj = g_$aldex_wi_p_adj, deseq2_p_adj = g_$deseq2_p_adj,
                           concordant = ifelse(g_$consensus_sig %in% c(TRUE, "TRUE"), "yes", "no"), stable = "not assessed"))
  })
  output$q_detail <- renderUI({
    t <- q_tax(); req(nrow(t)); al <- attr(q_hits(), "alias")
    tagList(
      card(card_header(HTML(sprintf("<b>%s</b> <span class='s-badge' style='background:%s'>%s</span>", htmltools::htmlEscape(t$name),
                                    RANK_COL[[t$rank]], t$rank))),
           div(class = "s-lin", t$lineage),
           if (!is.null(al) && t$raw == al && !grepl(norm(al), norm(q_d()), fixed = TRUE))
             tags$p(class = "text-muted", style = "font-size:12px", sprintf(
               "'%s' is not resolved to species with V3–V4 reads and SILVA; the genus %s is shown.", q_d(), al)),
           div(style = "display:flex;gap:28px;margin:8px 0", lapply(list(c("Swabs", paste0(t$n_swabs, "/96")),
             c("Mares", paste0(t$n_mares, "/12")), c("Mean", paste0(signif(t$mean_pct, 2), "%")),
             c("Max", paste0(signif(t$max_pct, 2), "%")), c("ASVs", t$n_asv)), function(x)
             div(div(style = "font-size:12px;color:#666", x[1]), div(style = "font-size:22px;font-weight:600", x[2])))),
           if (t$rank == "species") tags$p(class = "text-muted", style = "font-size:12px",
             "Species names are SILVA labels for V3–V4 ASVs and are tentative: related species can be (nearly) identical in this region, and only about a third of reads have a species name."),
           {u <- UNDER[vapply(names(UNDER), function(k) grepl(k, paste(t$lineage, t$name), fixed = TRUE), logical(1))]
            if (length(u)) tags$p(class = "text-muted", style = "font-size:12px", sprintf(
              "In the primer check (one type-strain sequence per taxon), the primers (341F/805R) had mismatches to %s; this taxon may be under-detected.", u[[1]]))}),
      layout_columns(col_widths = c(5, 7),
        card(card_header("Mean % per body site"), uiOutput("q_horse")),
        card(card_header("By body site (points = mares)"), plotlyOutput("q_box", height = 330))),
      card(card_header("Ground-contact vs elevated sites: significant differences"),
           tags$p(class = "text-muted", style = "font-size:12px; margin-bottom:4px",
                  "Only significant differences are shown (mare-level paired test, Benjamini–Hochberg adjusted P < 0.05); ",
                  "'Concordant set' = significant with the mare-level paired test, paired ALDEx2 and DESeq2, all in the same direction; 'Stable' = families that also meet this rule with all ALDEx2 variants (summed counts with Wilcoxon and paired t-test, per-swab values; assessed for families only). Shown for this taxon and the families and genera above or below it. Tests were run for ",
                  "families and genera with >0.5% in more than four swabs."),
           DTOutput("q_sig", height = "auto")),
      navset_card_tab(
        nav_panel("Per body site", DTOutput("q_site")),
        nav_panel("Per swab", DTOutput("q_swab")),
        nav_panel("Mare × body site", plotlyOutput("q_heat", height = 330))))
  })
  output$q_sig <- renderDT({
    d <- q_sig()
    if (!nrow(d)) return(datatable(data.frame(Result = "No significant difference for this taxon or related families/genera."),
                                   rownames = FALSE, options = list(dom = "t")))
    dt(round_df(d), options = list(dom = "Bt", scrollX = TRUE, pageLength = 50, buttons = c("copy", "csv", "excel")),
       colnames = c("Level", "Taxon", "Mean % ground", "Mean % elevated", "Higher at", "Mares (of 12)",
                                 "Paired adj. P", "ALDEx2 adj. P", "DESeq2 adj. P", "Concordant set", "Stable"))
  })
  output$q_site <- renderDT({
    d <- q_ab() %>% group_by(site, group) %>%
      summarise(mean = mean(pct), median = median(pct), min = min(pct), max = max(pct), mares_present = sum(pct > 0),
                .groups = "drop") %>% arrange(site)
    dt(round_df(d), colnames = c("Body site", "Site group", "Mean %", "Median %", "Min %", "Max %", "Mares with taxon (of 12)"),
       options = list(dom = "Bt", pageLength = 8, buttons = c("copy", "csv", "excel")))
  })
  output$q_swab <- renderDT({
    d <- q_ab() %>% left_join(smp %>% select(sample_id, age), by = "sample_id") %>%
      transmute(sample_id, mare, age, site, group, pct) %>% arrange(mare, site)
    dt(round_df(d), colnames = c("Swab", "Mare", "Age", "Body site", "Site group", "Relative abundance (%)"))
  })
  output$q_horse <- renderUI({ d <- q_ab(); v <- tapply(d$pct, d$site, mean)
    horse_svg(as.list(v), "q_click", NULL, "mean %", digits = if (max(v) < 1) 3 else 1) })
  output$q_box <- renderPlotly({ d <- q_ab()
    plot_ly(d, x = ~site, y = ~pct, color = ~group, colors = GCOL, type = "box", boxpoints = "all", jitter = 0.4,
            pointpos = 0, text = ~paste0(mare, ", ", site, ": ", signif(pct, 3), "%"), hoverinfo = "text") %>%
      layout(xaxis = list(title = "", categoryorder = "array", categoryarray = SITES),
             yaxis = list(title = "Relative abundance (%)"), showlegend = FALSE) })
  output$q_heat <- renderPlotly({ d <- q_ab()
    m <- tapply(d$pct, list(d$mare, d$site), sum)
    plot_ly(x = colnames(m), y = rownames(m), z = m, type = "heatmap", colorscale = "YlGnBu", reversescale = TRUE,
            hovertemplate = "%{y}, %{x}: %{z:.3g}%<extra></extra>") %>%
      layout(xaxis = list(title = ""), yaxis = list(title = "", autorange = "reversed")) })

  # ---- statistics
  output$s_pcoa <- renderPlotly({
    d <- smp; cc <- input$pc_col
    p <- plot_ly(d, x = ~pcoa1, y = ~pcoa2, type = "scatter", mode = "markers", marker = list(size = 9, opacity = 0.8),
                 text = ~paste0(mare, " · ", site, "<br>age ", age, " · Shannon ", round(shannon, 2)), hoverinfo = "text",
                 color = d[[cc]], colors = if (cc == "group") GCOL else if (cc == "age") "viridis" else NULL)
    layout(p, xaxis = list(title = paste0("PCo1 (", EXPL[1], "%)")), yaxis = list(title = paste0("PCo2 (", EXPL[2], "%)")))
  })
  output$s_perm <- renderDT({
    p <- ST$diversity_beta_permanova %>% mutate(model = gsub("horse", "mare", model))
    nd <- ST$diversity_sensitivity_no_dorsum; sl <- ST$site_level_summary
    extra <- bind_rows(
      if (!is.null(sl)) sl %>% filter(analysis == "PERMANOVA body site without dorsum, R2") %>%
        transmute(model = "body site, dorsum excluded, permutations within mare", R2 = estimate, p),
      if (!is.null(nd)) nd %>% filter(grepl("^PERMANOVA", analysis)) %>%
        transmute(model = "site group, dorsum excluded, permutations within mare", R2 = estimate, p),
      if (!is.null(sl)) sl %>% filter(analysis == "betadisper by body site (permutations within mare)") %>%
        transmute(model = "dispersion by body site (betadisper)", p))
    dt(round_df(bind_rows(p, extra)))
  })
  output$s_alpha <- renderDT(dt(round_df(mutate(ST$diversity_alpha_tests, metric = recode(metric,
    family_richness46 = "family richness (of 63 abundant families)", observed_asv_rarefied = "observed ASVs (rarefied, 4,223 reads)",
    shannon = "Shannon index")))))
  output$s_age <- renderDT(dt(round_df(ST$age_associations)))
  output$s_base <- renderPlotly({
    b <- ST$rf_baseline_single_variable; req(b)
    acc_col <- intersect(c("loho_accuracy"), names(b)); fcol <- intersect(c("feature"), names(b))
    b <- b %>% filter(!grepl("^random forest", .data[[fcol]])) %>% arrange(-.data[[acc_col]]) %>% head(10)
    b[[fcol]] <- recode(gsub("_", " ", b[[fcol]]), shannon = "Shannon index")
    rf <- ST$rf_stability_summary; rf_acc <- rf$estimate[grepl("^LOHO accuracy \\(95% CI", rf$check)][1]
    plot_ly(b, y = ~reorder(get(fcol), get(acc_col)), x = ~100 * get(acc_col), type = "bar", orientation = "h",
            marker = list(color = "#4E79A7"), text = ~paste0(round(100 * get(acc_col), 1), "%"), hoverinfo = "y+text") %>%
      layout(xaxis = list(title = "Correct site group (%)", range = c(40, 100)), yaxis = list(title = ""),
             shapes = list(list(type = "line", x0 = 100 * rf_acc, x1 = 100 * rf_acc, y0 = 0, y1 = 1, yref = "paper",
                                line = list(color = "#C0392B", dash = "dash"))),
             annotations = list(list(x = 100 * rf_acc, y = 1.04, yref = "paper", text = "random forest", showarrow = FALSE,
                                     font = list(color = "#C0392B", size = 11))))
  })
  output$s_roc <- renderPlotly({
    r <- ST$rf_stability_roc; req(r)
    plot_ly(r, x = ~1 - specificity, y = ~sensitivity, type = "scatter", mode = "lines", line = list(color = "#1f4e79")) %>%
      add_segments(x = 0, xend = 1, y = 0, yend = 1, line = list(color = "#bbbbbb", dash = "dot"), inherit = FALSE) %>%
      layout(showlegend = FALSE, xaxis = list(title = "1 − specificity"), yaxis = list(title = "Sensitivity"))
  })
  output$s_stab <- renderPlotly({
    n <- ST$noise_stability_summary; h <- ST$hopping_stability_summary; req(n)
    d <- bind_rows(n %>% mutate(type = "noise (CV %)"), if (!is.null(h)) h %>% mutate(type = "index swapping (%)"))
    plot_ly(d, x = ~level_pct, y = ~original_kept_min, color = ~type, colors = c("#F28E2B", "#4E79A7"),
            type = "scatter", mode = "lines+markers") %>%
      layout(xaxis = list(title = "Level (%)", type = "log"), yaxis = list(title = "Concordant families retained (minimum of 20 simulations)",
             range = c(0, max(d$original_families_differing) + 1)), legend = list(orientation = "h", y = -0.25))
  })
}

shinyApp(ui, server)
