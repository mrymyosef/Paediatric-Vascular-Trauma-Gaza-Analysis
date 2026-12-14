
# ---- 0. Settings ------------------------------------------------------------
file_in   <- if (file.exists("gazapvt_clean.csv")) "gazapvt_clean.csv" else file.choose()  # opens a window if not found
only_2025 <- FALSE                    # TRUE = protocol window (2025) only
out_dir   <- file.path(dirname(normalizePath(file_in)), "manuscript")   # saved next to the data file
FONT      <- "Times New Roman"
STYLE     <- "elsevier"               # "elsevier" (journal style, as in the published example) or "apa"
FIG_TITLES <- TRUE                    # TRUE = titles/notes inside figures (conference); FALSE = clean figures for the journal

# ---- 1. Packages ------------------------------------------------------------
options(repos = "https://cloud.r-project.org")
pkgs <- c("dplyr", "stringr", "tidyr", "ggplot2", "officer", "flextable", "writexl")
new  <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(tidyr); library(ggplot2)
  library(officer); library(flextable)
})
dir.create(out_dir, showWarnings = FALSE)

# ---- 2. Data ------------------------------------------------------------------
yn <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x == "Yes"))
vlab <- c("Femoral", "Popliteal", "Brachial", "Iliac", "Axillary",
          "Carotid", "Radial/Ulnar", "Tibial", "Truncal/great vessel", "Other")

all <- read.csv(file_in, stringsAsFactors = FALSE, na.strings = c("NA", ""),
                fileEncoding = "UTF-8-BOM") %>%
  mutate(across(where(is.character), str_squish)) %>%
  mutate(
    sex           = factor(sex, c("Male", "Female")),
    mechanism     = factor(recode(mechanism, "Crush" = "Crush/other"), c("Blast", "Gunshot", "Crush/other")),
    vessel        = factor(vessel, vlab),
    artery_vein   = factor(artery_vein, c("Artery only", "Vein only", "Artery and vein")),
    vessel_region = factor(vessel_region, c("Extremity", "Torso", "Neck")),
    limb          = factor(limb, c("Upper extremity", "Lower extremity")),
    hard_signs    = yn(hard_signs),
    t_surgery     = factor(t_to_surgery, c("<6 h", "6-24 h", ">24 h"), c("< 6 h", "6–24 h", "> 24 h")),
    mgmt          = factor(mgmt, c("Primary repair", "Interposition graft", "Shunt only", "Ligation")),
    fasciotomy    = yn(fasciotomy),
    ortho_fix     = yn(ortho_fix),
    polytrauma    = polytrauma == "Yes",
    reg_head_neck = reg_head_neck == 1, reg_chest = reg_chest == 1,
    reg_abdomen   = reg_abdomen == 1,   reg_extremity = reg_extremity == 1,
    c_theatre     = str_detect(coalesce(constraints, ""), "Theatre delay"),
    c_no_graft    = str_detect(coalesce(constraints, ""), "No graft"),
    c_no_blood    = str_detect(coalesce(constraints, ""), "No blood"),
    any_constraint= c_theatre | c_no_graft | c_no_blood,
    age_group     = cut(age_years, c(-Inf, 5, 11, 18), c("0–5", "6–11", "12–18")),
    combined_av   = artery_vein == "Artery and vein",
    multi_vessel  = !is.na(vessel_code2_n),
    period        = factor(ifelse(injury_year <= 2024, "2023–24", "2025–26"), c("2023–24", "2025–26")),
    limb_lost     = limb_salvage == "Lost",
    died          = mortality == 1,
    ligation      = mgmt == "Ligation",
    femoral_popliteal = vessel %in% c("Femoral", "Popliteal"),
    delay_6h      = ifelse(is.na(t_surgery), NA, t_surgery != "< 6 h")
  )

N_received <- nrow(all)
df <- if (only_2025) filter(all, injury_year == 2025) else all
N <- nrow(df)
ext <- filter(df, vessel_region == "Extremity")
n_ext <- nrow(ext)
cat("Analysed N =", N, "| extremity n =", n_ext, "| limb lost =", sum(ext$limb_lost), "\n")

# ---- 3. Helpers -----------------------------------------------------------------
wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d)
}
pc1   <- function(k, n) sprintf("%.1f", 100 * k / n)
npc   <- function(k, n) sprintf("%d (%.1f)", k, 100 * k / n)
ci_tx <- function(k, n) { ci <- wilson(k, n); sprintf("%d/%d (%.1f%%; 95%% CI %.1f–%.1f)", k, n, 100 * k / n, 100 * ci[1], 100 * ci[2]) }
# p values: Elsevier keeps the leading zero (0.037, < 0.001); APA drops it (.037, < .001)
p_apa <- function(p) {
  lz <- STYLE == "elsevier"
  f  <- function(v) if (lz) formatC(v, format = "f", digits = 3) else sub("^0", "", formatC(v, format = "f", digits = 3))
  ifelse(is.na(p), "", ifelse(p < .001, paste0("< ", if (lz) "0.001" else ".001"), sapply(p, f)))
}
p_txt <- function(p) ifelse(p < .001, paste0("p ", p_apa(p)), paste0("p = ", p_apa(p)))
mdn   <- function(x) { q <- quantile(x, c(.25, .5, .75), na.rm = TRUE); paste0(q[2], " (", q[1], "–", q[3], ")") }
fmt_or <- function(or, lo, hi) sprintf("%.2f [%.2f, %.2f]", or, lo, hi)

# ---- 4. Table 1: characteristics of the cohort ------------------------------
row  <- function(label, n = "", p = "") tibble(lab = label, n = as.character(n), pc = as.character(p))
grp  <- function(title, x) {
  x <- droplevels(factor(x[!is.na(x)])); tab <- table(x); d <- length(x)
  bind_rows(row(if (d < N) sprintf("%s (n = %d)", title, d) else title),
            row(paste0("   ", names(tab)), as.integer(tab), pc1(as.integer(tab), d)))
}
one  <- function(title, x, indent = TRUE) {
  d <- sum(!is.na(x)); k <- sum(x, na.rm = TRUE)
  row(paste0(if (indent) "   " else "", title, if (d < N) sprintf(" (n = %d)", d) else ""), k, pc1(k, d))
}
q_age <- quantile(df$age_years, c(.25, .5, .75))
T1 <- bind_rows(
  row("Age, years, Mdn (IQR)", mdn(df$age_years)),
  grp("Age group, years", df$age_group),
  grp("Sex", df$sex),
  grp("Year of injury", factor(df$injury_year)),
  grp("Mechanism of injury", df$mechanism),
  row("Body regions injured"),
  one("Head/neck", df$reg_head_neck), one("Chest", df$reg_chest),
  one("Abdomen", df$reg_abdomen),     one("Extremity", df$reg_extremity),
  one("Polytrauma (≥ 2 regions)", df$polytrauma),
  row("Vascular territory"),
  one("Upper extremity", df$limb == "Upper extremity" & !is.na(df$limb)),
  one("Lower extremity", df$limb == "Lower extremity" & !is.na(df$limb)),
  one("Torso", df$vessel_region == "Torso"),
  one("Neck", df$vessel_region == "Neck"),
  grp("Structure injured", df$artery_vein),
  one("More than one named vessel", df$multi_vessel, indent = FALSE),
  one("Hard signs of vascular injury", df$hard_signs == 1, indent = FALSE),
  grp("Time from injury to surgery", df$t_surgery),
  grp("Definitive vascular management", droplevels(df$mgmt[df$mgmt != "Shunt only"])),
  row("Adjunct procedures"),
  one("Fasciotomy", df$fasciotomy == 1), one("Orthopaedic fixation", df$ortho_fix == 1),
  row("Resource constraints reported"),
  one("Theatre delay", df$c_theatre), one("No graft available", df$c_no_graft), one("No blood", df$c_no_blood)
) %>% setNames(c("Characteristic", "n", "%"))

# ---- 5. Table 2: vessel, management and outcome ---------------------------------
T2 <- df %>% group_by(vessel) %>%
  summarise(n = n(), lig = sum(ligation), ext = all(vessel_region == "Extremity"),
            lost = sum(limb_lost), died = sum(died), .groups = "drop") %>%
  arrange(desc(n)) %>%
  transmute(`Primary vessel` = as.character(vessel), n = as.character(n), `%` = pc1(as.integer(n), N),
            `Ligation, n (%)` = npc(lig, as.integer(n)),
            `Limb lost, n (%)` = ifelse(ext, npc(lost, as.integer(n)), "—"),
            `Died, n (%)` = npc(died, as.integer(n)))
T2 <- bind_rows(T2, tibble(`Primary vessel` = "Total", n = as.character(N), `%` = "100.0",
                           `Ligation, n (%)` = npc(sum(df$ligation), N),
                           `Limb lost, n (%)` = npc(sum(ext$limb_lost), n_ext),
                           `Died, n (%)` = npc(sum(df$died), N)))

# ---- 6. Table 3: extremity injuries by limb outcome --------------------------
sal <- filter(ext, !limb_lost); lst <- filter(ext, limb_lost)
cmp_bin <- function(label, var) {
  x <- ext[[var]]; ok <- !is.na(x)
  tab <- table(factor(x[ok], c(FALSE, TRUE)), ext$limb_lost[ok])
  d_s <- sum(ok & !ext$limb_lost); d_l <- sum(ok & ext$limb_lost)
  lab <- if (sum(ok) < n_ext) sprintf("%s (n = %d)", label, sum(ok)) else label
  tibble(Characteristic = lab, Salvaged = npc(sum(x[ok & !ext$limb_lost]), d_s),
         Lost = npc(sum(x[ok & ext$limb_lost]), d_l), p = p_apa(fisher.test(tab)$p.value))
}
cmp_cat <- function(label, var) {
  x <- droplevels(ext[[var]]); ok <- !is.na(x)
  p <- fisher.test(table(x[ok], ext$limb_lost[ok]))$p.value
  lv <- levels(x)
  bind_rows(tibble(Characteristic = label, Salvaged = "", Lost = "", p = p_apa(p)),
            tibble(Characteristic = paste0("   ", lv),
                   Salvaged = sapply(lv, function(l) npc(sum(x[ok & !ext$limb_lost] == l), sum(ok & !ext$limb_lost))),
                   Lost     = sapply(lv, function(l) npc(sum(x[ok & ext$limb_lost] == l), sum(ok & ext$limb_lost))),
                   p = ""))
}
ext <- ext %>% mutate(female = sex == "Female", age_le11 = age_years <= 11, early = period == levels(period)[1],
                      blast = mechanism == "Blast", lower = limb == "Lower extremity",
                      mgmt3 = droplevels(mgmt[mgmt != "Shunt only"]))
T3 <- bind_rows(
  tibble(Characteristic = "Age, years, Mdn (IQR)", Salvaged = mdn(sal$age_years), Lost = mdn(lst$age_years),
         p = p_apa(wilcox.test(age_years ~ limb_lost, data = ext, exact = FALSE)$p.value)),
  cmp_bin("Age ≤ 11 years", "age_le11"),
  cmp_bin("Female sex", "female"),
  cmp_bin(sprintf("Injured %s", levels(ext$period)[1]), "early"),
  cmp_bin("Blast mechanism", "blast"),
  cmp_bin("Polytrauma", "polytrauma"),
  cmp_bin("Lower extremity", "lower"),
  cmp_bin("Femoral or popliteal vessel", "femoral_popliteal"),
  cmp_bin("Combined arterial and venous injury", "combined_av"),
  cmp_bin("More than one named vessel", "multi_vessel"),
  cmp_bin("Time to surgery ≥ 6 h", "delay_6h"),
  cmp_bin("Any resource constraint", "any_constraint"),
  cmp_cat("Definitive vascular management", "mgmt3"),
  cmp_bin("Fasciotomy", "fasciotomy"),
  cmp_bin("Orthopaedic fixation", "ortho_fix"),
  cmp_bin("In-hospital death", "died")
)
names(T3) <- c("Characteristic", sprintf("Limb salvaged (n = %d)", nrow(sal)),
               sprintf("Limb lost (n = %d)", nrow(lst)), "p")

# ---- 7. Table 4: logistic regression for limb loss --------------------------
uni <- function(label, var) {
  d <- ext[!is.na(ext[[var]]), ]
  m <- glm(reformulate(var, "limb_lost"), family = binomial, data = d)
  b <- coef(summary(m))[2, ]
  tibble(Factor = label, var = var,
         or = exp(b[1]), lo = exp(b[1] - 1.96 * b[2]), hi = exp(b[1] + 1.96 * b[2]), p = b[4],
         exposed = sprintf("%d/%d", sum(d[[var]] & d$limb_lost), sum(d[[var]])),
         unexposed = sprintf("%d/%d", sum(!d[[var]] & d$limb_lost), sum(!d[[var]])), n = nrow(d))
}
U <- bind_rows(
  uni("Ligation (vs repair or graft)", "ligation"),
  uni("Any resource constraint", "any_constraint"),
  uni(sprintf("Injured %s (vs %s)", levels(ext$period)[1], levels(ext$period)[2]), "early"),
  uni("Time to surgery ≥ 6 h", "delay_6h"),
  uni("Femoral or popliteal vessel", "femoral_popliteal"),
  uni("Female sex", "female"),
  uni("Blast mechanism", "blast"),
  uni("Combined arterial and venous injury", "combined_av"),
  uni("More than one named vessel", "multi_vessel"),
  uni("Polytrauma", "polytrauma"),
  uni("Age ≤ 11 years", "age_le11")
)
# Multivariable model: prespecified, limited to 3 covariates (~10 events per variable)
adj_vars <- c("ligation", "early", "femoral_popliteal")
M <- glm(reformulate(adj_vars, "limb_lost"), family = binomial, data = ext)
mb <- coef(summary(M))[-1, , drop = FALSE]
A <- tibble(var = adj_vars, aor = exp(mb[, 1]), alo = exp(mb[, 1] - 1.96 * mb[, 2]),
            ahi = exp(mb[, 1] + 1.96 * mb[, 2]), ap = mb[, 4])
auc <- with(data.frame(p = fitted(M), y = ext$limb_lost),
            (mean(rank(p)[y]) - (sum(y) + 1) / 2) / sum(!y))
T4 <- U %>% left_join(A, by = "var") %>%
  transmute(Factor, Exposed = exposed, Unexposed = unexposed,
            `OR [95% CI]` = fmt_or(or, lo, hi), p = p_apa(p),
            `aOR [95% CI]` = ifelse(is.na(aor), "—", fmt_or(aor, alo, ahi)),
            `p ` = ifelse(is.na(ap), "", p_apa(ap)))

# ---- 8. Outcomes and trend tests --------------------------------------------
t_tab <- ext %>% filter(!is.na(t_surgery)) %>% group_by(t_surgery) %>%
  summarise(k = sum(limb_lost), n = n(), .groups = "drop")
trend_p <- prop.trend.test(t_tab$k, t_tab$n)$p.value
per_tab <- ext %>% group_by(period) %>%
  summarise(n = n(), lig = sum(ligation), lost = sum(limb_lost), .groups = "drop")
p_lig  <- fisher.test(table(ext$period, ext$ligation))$p.value
p_loss <- fisher.test(table(ext$period, ext$limb_lost))$p.value
mort_by <- df %>% group_by(vessel_region) %>% summarise(k = sum(died), n = n(), .groups = "drop")
p_mort <- fisher.test(table(df$vessel_region, df$died))$p.value
n_amp_any    <- sum(ext$sec_amputation == 1)
n_amp_strict <- sum(ext$sec_amputation == 1 & !ext$ligation)

# ---- 9. Supplementary tables --------------------------------------------------
vars_miss <- c(age_years = "Age", sex = "Sex", mechanism = "Mechanism", vessel = "Primary vessel",
               artery_vein = "Structure injured", vessel_region = "Vascular territory",
               hard_signs = "Hard signs", t_surgery = "Time to surgery", mgmt = "Vascular management",
               fasciotomy = "Fasciotomy", ortho_fix = "Orthopaedic fixation", weight_kg = "Weight",
               limb_salvage = "Limb outcome", mortality = "In-hospital mortality")
S1 <- tibble(Variable = unname(vars_miss),
             `Missing, n` = sapply(names(vars_miss), function(v) sum(is.na(df[[v]]))),
             `%` = pc1(sapply(names(vars_miss), function(v) sum(is.na(df[[v]]))), N)) %>%
  mutate(`Missing, n` = as.character(`Missing, n`))

lig_or <- function(d) {
  m <- glm(limb_lost ~ ligation, family = binomial, data = d); b <- coef(summary(m))[2, ]
  fmt_or(exp(b[1]), exp(b[1] - 1.96 * b[2]), exp(b[1] + 1.96 * b[2]))
}
e25 <- filter(ext, injury_year == 2025)
S2 <- tibble(
  Analysis = c("Main analysis (all years)",
               "Injuries in 2025 only (protocol window)",
               "Secondary amputation after attempted revascularisation only*"),
  n = as.character(c(n_ext, nrow(e25), n_ext)),
  `Limb loss, n (%)` = c(npc(sum(ext$limb_lost), n_ext), npc(sum(e25$limb_lost), nrow(e25)),
                         npc(n_amp_strict, n_ext)),
  `Ligation OR [95% CI]` = c(lig_or(ext), lig_or(e25), "—"))

# ---- 10. Figures (NEJM colours, clear labels: n (%) and 95% CI) --------------
BLUE_L <- "#9CC2DE"; BLUE_M <- "#629DC2"; BLUE_D <- "#2F6E96"; GREY <- "#949598"
INK    <- "#414040"; GRID <- "#E6E8EB"

theme_pvt <- function(base = 13) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(
      plot.title    = element_text(face = "bold", size = base + 3, colour = INK, margin = margin(b = 4)),
      plot.subtitle = element_text(size = base - 1, colour = INK, margin = margin(b = 10)),
      plot.caption  = element_text(size = base - 3, colour = "grey35", hjust = 0, margin = margin(t = 10)),
      plot.title.position = "plot", plot.caption.position = "plot",
      axis.title    = element_text(face = "bold", colour = INK),
      axis.text     = element_text(colour = INK, size = base - 1),
      axis.line.x   = element_line(colour = INK), axis.ticks.x = element_line(colour = INK),
      panel.grid.major.y = element_line(colour = GRID), panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      legend.position = "top", legend.justification = "left",
      legend.text   = element_text(size = base - 1, colour = INK), legend.title = element_blank(),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin   = margin(14, 18, 10, 14))
}
# Journal figures: title and notes go in the Word caption, so they are removed from the image
save_fig <- function(p, name, w, h) {
  if (!FIG_TITLES) p <- p + labs(title = NULL, subtitle = NULL, caption = NULL)
  ggsave(file.path(out_dir, paste0(name, ".png")),  p, width = w, height = h, dpi = 600)
  ggsave(file.path(out_dir, paste0(name, ".tiff")), p, width = w, height = h, dpi = 600, compression = "lzw")
  ggsave(file.path(out_dir, paste0(name, ".pdf")),  p, width = w, height = h,
         device = if (capabilities("cairo")) cairo_pdf else "pdf")
  print(p)
}
wci  <- function(d) d %>% rowwise() %>% mutate(p = k / n, lo = wilson(k, n)[1], hi = wilson(k, n)[2]) %>% ungroup()
pct  <- function(v) paste0(round(100 * v), "%")
pfig <- function(p) if (p < .001) "p < 0.001" else sprintf("p = %.3f", p)

# Figure 1: STROBE flow diagram
box <- function(x, y, lab, fill = "white")
  geom_label(aes(x, y, label = lab), data = data.frame(x, y, lab), size = 4.2, colour = INK, fill = fill,
             label.r = unit(3, "pt"), label.padding = unit(8, "pt"), lineheight = 1, fontface = "bold")
arr <- function(x, y, xend, yend)
  geom_segment(aes(x, y, xend = xend, yend = yend), data = data.frame(x, y, xend, yend),
               arrow = arrow(length = unit(2.5, "mm"), type = "closed"), colour = INK, linewidth = .5)
fig1 <- ggplot() +
  arr(.5, .82, .5, .68) + arr(.5, .53, .27, .38) + arr(.5, .53, .73, .38) +
  { if (N_received > N) list(arr(.5, .75, .66, .75),
      box(.82, .75, sprintf("Excluded: injury outside 2025\n(n = %d)", N_received - N))) } +
  box(.5, .88, sprintf("Records received\n(n = %d)", N_received)) +
  box(.5, .61, sprintf("Children analysed\n(n = %d)", N), fill = "#EAF2F8") +
  box(.27, .28, sprintf("Extremity vascular injury\n(n = %d)\n\nLimb salvaged: %d\nLimb lost: %d",
                        n_ext, sum(!ext$limb_lost), sum(ext$limb_lost)), fill = "#EAF2F8") +
  box(.73, .28, sprintf("Torso or neck vascular injury\n(n = %d)\n\nLimb outcome\nnot applicable", N - n_ext)) +
  xlim(0, 1) + ylim(.1, .97) +
  labs(title = "Flow of children through the study") +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 16, colour = INK),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(14, 14, 14, 14))
save_fig(fig1, "Figure1_flow", 8, 6)

# Figure 2: mechanism of injury (donut, labels outside)
mech <- df %>% count(mechanism) %>%
  mutate(p = n / N, ymax = cumsum(n), ymin = lag(ymax, default = 0), ymid = (ymin + ymax) / 2,
         lab = sprintf("%s\n%d (%.1f%%)", mechanism, n, 100 * p),
         f = ymid / N, hj = ifelse(f < .45, 1, ifelse(f > .55 & f < .95, 0, .5)))
fig2 <- ggplot(mech) +
  geom_rect(aes(xmin = 1.6, xmax = 2.6, ymin = ymin, ymax = ymax, fill = mechanism), colour = "white", linewidth = 1.2) +
  geom_text(aes(x = 2.1, y = ymid, label = ifelse(p >= .08, pct(p), "")), colour = "white", fontface = "bold", size = 6.5) +
  geom_text(aes(x = 2.95, y = ymid, label = lab, hjust = hj), colour = INK, size = 4.8, lineheight = .95, fontface = "bold") +
  annotate("text", x = 0, y = 0, label = paste0("N = ", N, "\nchildren"), colour = INK, size = 5.5,
           fontface = "bold", lineheight = .9) +
  coord_polar(theta = "y", direction = -1) + xlim(0, 3.6) +
  scale_fill_manual(values = c(Blast = BLUE_D, Gunshot = BLUE_M, "Crush/other" = GREY), guide = "none") +
  labs(title = "Mechanism of injury", subtitle = "Children with vascular injury, Gaza") +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 16, colour = INK),
        plot.subtitle = element_text(colour = INK, margin = margin(b = 4)),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(14, 14, 14, 14))
save_fig(fig2, "Figure2_mechanism", 6.5, 6.5)

# Figure 3: primary vessel injured, coloured by vascular territory
df <- df %>% mutate(terr = factor(ifelse(vessel_region == "Extremity", as.character(limb), as.character(vessel_region)),
                                  c("Lower extremity", "Upper extremity", "Torso", "Neck")))
vc <- df %>% count(vessel, terr) %>% group_by(vessel) %>%
  summarise(terr = terr[which.max(n)], n = sum(n), .groups = "drop") %>% mutate(p = n / N)
fig3 <- ggplot(vc, aes(reorder(vessel, n), n, fill = terr)) +
  geom_col(width = .72) +
  geom_text(aes(label = sprintf("%d  (%.1f%%)", n, 100 * p)), hjust = -.08, size = 4.3, colour = INK, fontface = "bold") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, .28))) +
  scale_fill_manual(values = c("Lower extremity" = BLUE_D, "Upper extremity" = BLUE_M, Torso = BLUE_L, Neck = GREY), drop = FALSE) +
  labs(title = "Primary vessel injured", subtitle = sprintf("N = %d children; colour shows vascular territory", N),
       x = NULL, y = "Number of children") +
  theme_pvt() + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID),
                      axis.text.y = element_text(size = 13, face = "bold"))
save_fig(fig3, "Figure3_vessels", 8.5, 6)

# Figure 4: definitive vascular management by territory (100% stacked)
d_mg <- df %>% filter(!is.na(mgmt)) %>% mutate(mgmt = droplevels(mgmt)) %>%
  count(terr, mgmt) %>% group_by(terr) %>% mutate(tot = sum(n), p = n / tot) %>% ungroup()
fig4 <- ggplot(d_mg, aes(p, factor(terr, rev(levels(terr))), fill = mgmt)) +
  geom_col(width = .66, colour = "white", linewidth = .6, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(p >= .07, sprintf("%s\n(%d)", pct(p), n), "")),
            position = position_stack(vjust = .5, reverse = TRUE), size = 3.9, colour = "white", fontface = "bold", lineheight = .9) +
  scale_x_continuous(labels = pct, expand = c(0, 0)) +
  scale_y_discrete(labels = function(x) paste0(x, "\n(n = ", d_mg$tot[match(x, d_mg$terr)], ")")) +
  scale_fill_manual(values = c("Primary repair" = BLUE_D, "Interposition graft" = BLUE_M, "Shunt only" = BLUE_L, Ligation = GREY)) +
  labs(title = "Definitive vascular management by territory", subtitle = sprintf("N = %d children", N),
       x = "Children within each territory", y = NULL) +
  theme_pvt() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(face = "bold"))
save_fig(fig4, "Figure4_management", 9, 5.5)

# Figure 5: forest plot with OR (95% CI) column
fp <- bind_rows(U %>% transmute(Factor, var, est = or, lo, hi, p, type = "Unadjusted"),
                U %>% inner_join(A, by = "var") %>% transmute(Factor, var, est = aor, lo = alo, hi = ahi, p = ap, type = "Adjusted")) %>%
  mutate(Factor = factor(Factor, rev(U$Factor)), type = factor(type, c("Unadjusted", "Adjusted")),
         txt = sprintf("%.2f (%.2f–%.2f)", est, lo, hi), sig = p < .05)
fig5 <- ggplot(fp, aes(est, Factor, colour = type, shape = type)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = INK, linewidth = .7) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .18, linewidth = 1.1, position = position_dodge(.7)) +
  geom_point(size = 4, stroke = 1.4, position = position_dodge(.7)) +
  geom_text(aes(x = 60, label = txt, fontface = ifelse(sig, "bold", "plain")), hjust = 0, size = 4.1,
            colour = INK, position = position_dodge(.7), show.legend = FALSE) +
  scale_x_log10(breaks = c(.25, .5, 1, 2, 5, 10, 25), labels = c("0.25", "0.5", "1", "2", "5", "10", "25")) +
  coord_cartesian(xlim = c(.15, 40), clip = "off") +
  scale_colour_manual(values = c(Unadjusted = BLUE_D, Adjusted = "#17384F")) +
  scale_shape_manual(values = c(Unadjusted = 15, Adjusted = 16)) +
  annotate("text", x = 60, y = nrow(U) + .85, label = "OR (95% CI)", hjust = 0, fontface = "bold", colour = INK, size = 4.2) +
  annotate("text", x = .9, y = nrow(U) + .85, label = "← Lower risk", hjust = 1, colour = INK, size = 4, fontface = "bold") +
  annotate("text", x = 1.1, y = nrow(U) + .85, label = "Higher risk →", hjust = 0, colour = INK, size = 4, fontface = "bold") +
  labs(title = "Factors associated with limb loss",
       subtitle = sprintf("Extremity vascular injuries (n = %d; %d limbs lost)", n_ext, sum(ext$limb_lost)),
       x = "Odds ratio (log scale)", y = NULL,
       caption = "Adjusted model includes ligation, period of injury and femoral or popliteal vessel. Bold = p < 0.05.") +
  theme_pvt() + theme(panel.grid.major.y = element_blank(),
                      axis.text.y = element_text(size = 13, colour = "black"), panel.grid.major.x = element_line(colour = "#D5D8DC"),
                      legend.text = element_text(size = 13, colour = "black", face = "bold"), plot.margin = margin(14, 150, 10, 14))
save_fig(fig5, "Figure5_forest", 11, 8)

# Figure 6: limb loss by time from injury to surgery
d_t <- t_tab %>% wci()
fig6 <- ggplot(d_t, aes(t_surgery, p, fill = t_surgery)) +
  geom_col(width = .62, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .14, colour = INK, linewidth = .6) +
  geom_label(aes(y = hi, label = sprintf("%s\n%d of %d", pct(p), k, n)), vjust = -.15, size = 4.6, colour = INK,
             fill = "white", label.size = 0, fontface = "bold", lineheight = .9) +
  scale_fill_manual(values = c(BLUE_L, BLUE_M, BLUE_D)) +
  scale_y_continuous(labels = pct, limits = c(0, 1.2), breaks = seq(0, 1, .25), expand = c(0, 0)) +
  labs(title = "Limb loss by time from injury to surgery",
       subtitle = sprintf("Extremity vascular injuries with known time to surgery (n = %d of %d)", sum(d_t$n), n_ext),
       x = "Time from injury to surgery", y = "Limb lost",
       caption = sprintf("Error bars: Wilson 95%% CI. Cochran–Armitage test for trend, %s.", pfig(trend_p))) +
  theme_pvt()
save_fig(fig6, "Figure6_time_to_surgery", 7.5, 6)

# Figure 7: ligation and limb loss by period of injury
d_p <- bind_rows(per_tab %>% transmute(period, what = "Ligation", k = lig, n),
                 per_tab %>% transmute(period, what = "Limb lost", k = lost, n)) %>% wci()
fig7 <- ggplot(d_p, aes(period, p, fill = what, group = what)) +
  geom_col(position = position_dodge(.78), width = .7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.78), width = .14, colour = INK, linewidth = .6) +
  geom_label(aes(y = hi, label = sprintf("%s\n%d of %d", pct(p), k, n)), position = position_dodge(.78),
             vjust = -.15, size = 4.2, colour = INK, fill = "white", label.size = 0, fontface = "bold", lineheight = .9) +
  scale_fill_manual(values = c(Ligation = BLUE_L, `Limb lost` = BLUE_D)) +
  scale_y_continuous(labels = pct, limits = c(0, 1.2), breaks = seq(0, 1, .25), expand = c(0, 0)) +
  labs(title = "Ligation and limb loss by period of injury", subtitle = sprintf("Extremity vascular injuries (n = %d)", n_ext),
       x = "Period of injury", y = "Children with extremity injury",
       caption = sprintf("Error bars: Wilson 95%% CI. Fisher’s exact test: ligation %s; limb loss %s.", pfig(p_lig), pfig(p_loss))) +
  theme_pvt()
save_fig(fig7, "Figure7_period", 7.5, 6)

# ---- 11. Word document ------------------------------------------------------
txt  <- function(x, bold = FALSE, italic = FALSE, size = 12)
  ftext(x, fp_text(font.family = FONT, font.size = size, bold = bold, italic = italic))
para <- function(doc, ..., align = "left", line = 2, after = 0, keep = FALSE, indent = 0)
  body_add_fpar(doc, fpar(..., fp_p = fp_par(text.align = align, line_spacing = line, padding.bottom = after,
                                             keep_with_next = keep, padding.left = indent)))
# Headings: Elsevier = numbered, sentence case, subheadings italic; APA = bold, centred level 1
sec <- c(h1 = 2, h2 = 0)
sentence <- function(x) paste0(substr(x, 1, 1), tolower(substring(x, 2)))
H1 <- function(doc, x, num = NULL) {
  if (STYLE == "elsevier") {
    if (!is.null(num)) sec[["h1"]] <<- num; sec[["h2"]] <<- 0
    para(doc, txt(sprintf("%d. %s", sec[["h1"]], sentence(x)), bold = TRUE), keep = TRUE, line = 1.5)
  } else para(doc, txt(x, bold = TRUE), align = "center", keep = TRUE)
}
H2 <- function(doc, x) {
  if (STYLE == "elsevier") {
    sec[["h2"]] <<- sec[["h2"]] + 1
    para(doc, txt(sprintf("%d.%d. %s", sec[["h1"]], sec[["h2"]], sentence(x)), italic = TRUE), keep = TRUE, line = 1.5)
  } else para(doc, txt(x, bold = TRUE), keep = TRUE)
}
P  <- function(doc, x) {
  if (STYLE == "elsevier") x <- gsub("Figure (\\d)", "Fig. \\1", gsub("Figures (\\d)", "Figs. \\1", x))
  para(doc, txt(x), indent = 0, line = if (STYLE == "elsevier") 1.5 else 2)
}

apa_table <- function(doc, data, number, title, note = NULL, widths = NULL, prefix = "Table ") {
  data <- as.data.frame(data, check.names = FALSE)
  if (STYLE == "elsevier") {            # Elsevier: spell out "median"
    data[[1]] <- sub("Mdn", "median", data[[1]])
    for (j in 2:ncol(data)) data[[j]] <- sub("^\\.", "0.", sub("^< \\.", "< 0.", data[[j]]))
    if (!is.null(note)) note <- sub("Mdn = median; ", "", gsub("Mdn", "median", note))
  }
  doc <- para(doc, txt(paste0(prefix, number), bold = TRUE), line = 1, keep = TRUE)
  doc <- para(doc, txt(if (STYLE == "elsevier") sentence(title) else title, italic = STYLE != "elsevier"),
              line = 1, after = 6, keep = TRUE)
  k <- ncol(data)
  if (is.null(widths)) widths <- c(6.3 * .45, rep(6.3 * .55 / (k - 1), k - 1))
  sub_rows <- which(grepl("^\\s", data[[1]]))
  ft <- flextable(data) %>% font(fontname = FONT, part = "all") %>% fontsize(size = 10, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(width = 1), part = "header") %>%
    hline_bottom(border = fp_border(width = 1.5), part = "body") %>%
    fontsize(size = if (k >= 6) 9 else 10, part = "all") %>%
    align(j = 1, align = "left", part = "all") %>% align(j = 2:k, align = "center", part = "all") %>%
    padding(padding.top = 1.5, padding.bottom = 1.5, part = "all") %>%
    padding(i = sub_rows, j = 1, padding.left = 16) %>%
    set_table_properties(layout = "fixed") %>% width(j = 1:k, width = widths)
  doc <- body_add_flextable(doc, ft, align = "left")
  if (!is.null(note)) doc <- if (STYLE == "elsevier") para(doc, txt(note, size = 9), line = 1) else
    para(doc, txt("Note. ", italic = TRUE, size = 10), txt(note, size = 10), line = 1)
  body_add_par(doc, "")
}
add_fig <- function(doc, number, title, file, note, w, h) {
  if (STYLE == "elsevier") {           # image first, caption below: "Fig. 1. Title. Note"
    doc <- body_add_img(doc, file.path(out_dir, file), width = w, height = h)
    doc <- para(doc, txt(sprintf("Fig. %d. ", number), bold = TRUE, size = 10),
                txt(paste0(sentence(title), ". ", note), size = 10), line = 1)
    return(body_add_par(doc, ""))
  }
  doc <- para(doc, txt(paste("Figure", number), bold = TRUE), line = 1, keep = TRUE)
  doc <- para(doc, txt(title, italic = TRUE), line = 1, after = 6, keep = TRUE)
  doc <- body_add_img(doc, file.path(out_dir, file), width = w, height = h)
  doc <- para(doc, txt("Note. ", italic = TRUE, size = 10), txt(note, size = 10), line = 1)
  body_add_par(doc, "")
}

# numbers for the text
u   <- function(v) U[U$var == v, ]; a <- function(v) A[A$var == v, ]
ort <- function(r) sprintf("OR %.2f, 95%% CI %.2f–%.2f; %s", r$or, r$lo, r$hi, p_txt(r$p))
aort<- function(r) sprintf("aOR %.2f, 95%% CI %.2f–%.2f; %s", r$aor, r$alo, r$ahi, p_txt(r$ap))
mg  <- table(df$mgmt)
top <- df %>% count(vessel, sort = TRUE)

doc <- read_docx() %>%
  body_set_default_section(prop_section(page_size = page_size(width = 8.27, height = 11.69),
                                        page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1)))

doc <- H2(doc, "Statistical analysis")   # numbered 2.1 in Elsevier style; renumber to fit your Methods
doc <- P(doc, paste0(
  "Categorical variables are reported as counts and percentages and continuous variables as median and interquartile range (IQR). ",
  "Percentages were calculated using the number of children with available data for each variable; no missing values were imputed. ",
  "95% confidence intervals (CIs) for proportions were calculated with the Wilson method. ",
  "Limb outcomes were analysed among children with extremity vascular injury; children with torso or neck injuries were excluded from limb outcome analyses. ",
  "Children with and without limb loss were compared with Fisher’s exact test for categorical variables and the Mann–Whitney U test for continuous variables. ",
  "Factors associated with limb loss were examined with logistic regression and reported as odds ratios (ORs) with 95% CIs. ",
  sprintf("Because of the limited number of events (n = %d), the multivariable model was restricted to three prespecified covariates (ligation, period of injury and femoral or popliteal injury). ", sum(ext$limb_lost)),
  "Trends across time-to-surgery categories were assessed with the Cochran–Armitage test. ",
  "Sensitivity analyses restricted the cohort to injuries in 2025 and applied a stricter definition of secondary amputation. ",
  sprintf("A two-sided p < %s was considered statistically significant. ", if (STYLE == "elsevier") "0.05" else ".05"),
  sprintf("Analyses were performed in R version %s.", paste(R.version$major, R.version$minor, sep = "."))))

doc <- H1(doc, "Results", num = 3)
doc <- H2(doc, "Study Population")
sh <- function(k, n) sprintf("%d/%d, %.1f%%", k, n, 100 * k / n)
doc <- P(doc, sprintf(paste0(
  "A total of %d children with vascular injury were included (Figure 1). The median age was %s years, and %d (%.1f%%) were boys. ",
  "Most injuries occurred in 2025 (%s). Blast was the most common mechanism of injury (%s), followed by gunshot (%s) (Table 1, Figure 2)."),
  N, mdn(df$age_years), sum(df$sex == "Male"), 100 * mean(df$sex == "Male"),
  sh(sum(df$injury_year == 2025), N), sh(sum(df$mechanism == "Blast"), N), sh(sum(df$mechanism == "Gunshot"), N)))

doc <- H2(doc, "Pattern of Vascular Injury")
doc <- P(doc, sprintf(paste0(
  "Vascular injuries involved the extremities in %d children (%.1f%%; lower extremity %d, upper extremity %d), the torso in %d (%.1f%%) and the neck in %d (%.1f%%). ",
  "The femoral (n = %d), popliteal (n = %d) and brachial (n = %d) vessels were most frequently injured (Table 2, Figure 3). ",
  "Combined arterial and venous injury was present in %d children (%.1f%%), and %d (%.1f%%) had injuries to two or more body regions."),
  n_ext, 100 * n_ext / N, sum(df$limb == "Lower extremity", na.rm = TRUE), sum(df$limb == "Upper extremity", na.rm = TRUE),
  sum(df$vessel_region == "Torso"), 100 * mean(df$vessel_region == "Torso"),
  sum(df$vessel_region == "Neck"), 100 * mean(df$vessel_region == "Neck"),
  sum(df$vessel == "Femoral"), sum(df$vessel == "Popliteal"), sum(df$vessel == "Brachial"),
  sum(df$combined_av), 100 * mean(df$combined_av), sum(df$polytrauma), 100 * mean(df$polytrauma)))

doc <- H2(doc, "Operative Management")
doc <- P(doc, sprintf(paste0(
  "Definitive vascular management was primary repair in %d children (%.1f%%), interposition grafting in %d (%.1f%%) and ligation in %d (%.1f%%) (Figure 4). ",
  "Fasciotomy was performed in %d (%.1f%%) and orthopaedic fixation in %d (%.1f%%). ",
  "Time from injury to surgery was available for %d children (%.1f%%), of whom %d (%.1f%%) underwent surgery within 6 h."),
  mg[["Primary repair"]], 100 * mg[["Primary repair"]] / N, mg[["Interposition graft"]], 100 * mg[["Interposition graft"]] / N,
  mg[["Ligation"]], 100 * mg[["Ligation"]] / N,
  sum(df$fasciotomy == 1, na.rm = TRUE), 100 * mean(df$fasciotomy == 1, na.rm = TRUE),
  sum(df$ortho_fix == 1, na.rm = TRUE), 100 * mean(df$ortho_fix == 1, na.rm = TRUE),
  sum(!is.na(df$t_surgery)), 100 * mean(!is.na(df$t_surgery)),
  sum(df$t_surgery == "< 6 h", na.rm = TRUE), 100 * mean(df$t_surgery == "< 6 h", na.rm = TRUE)))

doc <- H2(doc, "Outcomes")
doc <- P(doc, sprintf(paste0(
  "Among %d children with extremity vascular injury, the limb was lost in %s. ",
  "Using a stricter definition that excluded amputation after primary ligation, secondary amputation occurred in %s. ",
  "In-hospital mortality was %s overall and %s by vascular territory (extremity %d/%d, torso %d/%d, neck %d/%d; %s)."),
  n_ext, ci_tx(sum(ext$limb_lost), n_ext), ci_tx(n_amp_strict, n_ext), ci_tx(sum(df$died), N),
  if (p_mort < .05) "differed significantly" else "did not differ significantly",
  mort_by$k[1], mort_by$n[1], mort_by$k[2], mort_by$n[2], mort_by$k[3], mort_by$n[3], p_txt(p_mort)))

doc <- H2(doc, "Factors Associated With Limb Loss")
sig3 <- T3 %>% filter(p != "", (p == "< .001") | suppressWarnings(as.numeric(paste0("0", p)) < .05)) %>%
  pull(Characteristic) %>% sub(" \\(n = \\d+\\)", "", .) %>% tolower()
lst_join <- function(x) if (length(x) <= 1) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
sig_u <- U %>% filter(p < .05)
adj_lab <- c(ligation = "ligation", early = "period of injury", femoral_popliteal = "femoral or popliteal injury")
adj_sig <- A$var[A$ap < .05]; adj_ns <- A$var[A$ap >= .05]
adj_txt <- function(v) sprintf("%s (%s)", adj_lab[[v]], aort(a(v)))
doc <- P(doc, paste0(
  sprintf("Compared with children whose limb was salvaged, children with limb loss differed significantly in the following characteristics: %s (Table 3). ",
          lst_join(sig3)),
  sprintf("In univariable analysis, limb loss was associated with %s (Table 4, Figure 5). ",
          lst_join(sprintf("%s (%s)", tolower(sig_u$Factor), sapply(sig_u$var, function(v) ort(u(v)))))),
  if (length(adj_sig)) sprintf("In the multivariable model, %s remained independently associated with limb loss", lst_join(sapply(adj_sig, adj_txt))) else "No factor remained independently associated with limb loss in the multivariable model",
  if (length(adj_ns)) sprintf(", whereas %s was not (%s)", lst_join(adj_lab[adj_ns]), paste(sapply(adj_ns, function(v) aort(a(v))), collapse = "; ")) else "",
  sprintf(" (AUC = %.2f). ", auc),
  sprintf("%s (%s; Figure 6). ",
          if (trend_p < .05) "Limb loss increased with longer time from injury to surgery" else "Limb loss was more frequent with longer time from injury to surgery, although the trend was not statistically significant",
          p_txt(trend_p)),
  sprintf("Ligation decreased from %d/%d (%.1f%%) in %s to %d/%d (%.1f%%) in %s (%s), and limb loss decreased from %d/%d (%.1f%%) to %d/%d (%.1f%%) (%s; Figure 7).",
          per_tab$lig[1], per_tab$n[1], 100 * per_tab$lig[1] / per_tab$n[1], per_tab$period[1],
          per_tab$lig[2], per_tab$n[2], 100 * per_tab$lig[2] / per_tab$n[2], per_tab$period[2], p_txt(p_lig),
          per_tab$lost[1], per_tab$n[1], 100 * per_tab$lost[1] / per_tab$n[1],
          per_tab$lost[2], per_tab$n[2], 100 * per_tab$lost[2] / per_tab$n[2], p_txt(p_loss))))

doc <- body_add_break(doc)
doc <- apa_table(doc, T1, 1, "Characteristics of Children With Vascular Injury",
  note = sprintf("N = %d. Where data were incomplete, the number of children with data is shown in parentheses and percentages use that number. Mdn = median; IQR = interquartile range. Resource constraints could be reported more than once per child.", N),
  widths = c(3.7, 1.3, 1.3))
doc <- apa_table(doc, T2, 2, "Primary Vessel Injured, Ligation and Outcome",
  note = "Percentages in the first % column use all children; other percentages use children with that vessel. Limb loss is not applicable (—) to torso and neck vessels; the total row uses children with extremity injury as the denominator.",
  widths = c(1.7, .55, .6, 1.15, 1.15, 1.15))
doc <- apa_table(doc, T3, 3, "Characteristics of Children With Extremity Vascular Injury by Limb Outcome",
  note = "Data are n (%) or Mdn (IQR). Where data were incomplete, the number of children with data is shown in parentheses. p values from Fisher’s exact test or the Mann–Whitney U test.",
  widths = c(2.7, 1.35, 1.35, .9))
doc <- apa_table(doc, T4, 4, "Logistic Regression Analysis of Factors Associated With Limb Loss",
  note = sprintf("n = %d children with extremity vascular injury (%d limb losses). Exposed and unexposed columns show limb losses/children in each group. OR = odds ratio; aOR = adjusted odds ratio from a multivariable model including ligation, period of injury and femoral or popliteal injury; CI = confidence interval (Wald). — = not included in the multivariable model.", n_ext, sum(ext$limb_lost)),
  widths = c(1.45, .55, .65, 1.2, .62, 1.2, .62))

doc <- body_add_break(doc)
doc <- add_fig(doc, 1, "Flow of Children Through the Study", "Figure1_flow.png",
  "Limb outcomes were analysed only for children with extremity vascular injury.", 6.3, 4.73)
doc <- add_fig(doc, 2, "Mechanism of Injury", "Figure2_mechanism.png",
  sprintf("N = %d children. Values are n (%%).", N), 4.5, 4.5)
doc <- add_fig(doc, 3, "Primary Vessel Injured", "Figure3_vessels.png",
  sprintf("N = %d children; one primary vessel per child. Bar colour shows vascular territory. Values are n (%%).", N), 6.3, 4.45)
doc <- add_fig(doc, 4, "Definitive Vascular Management by Territory", "Figure4_management.png",
  sprintf("N = %d children. Values are percentages within each territory (n).", N), 6.3, 3.85)
doc <- add_fig(doc, 5, "Unadjusted and Adjusted Odds Ratios for Limb Loss", "Figure5_forest.png",
  sprintf("Extremity vascular injuries (n = %d). Squares show unadjusted ORs; circles show adjusted ORs from the multivariable model including ligation, period of injury and femoral or popliteal injury. Horizontal lines are 95%% CIs; the x-axis is logarithmic. Bold values: p < 0.05.", n_ext), 6.3, 4.58)
doc <- add_fig(doc, 6, "Limb Loss by Time From Injury to Surgery", "Figure6_time_to_surgery.png",
  sprintf("Extremity vascular injuries with known time to surgery (n = %d of %d). Error bars are Wilson 95%% CIs. Cochran–Armitage test for trend, %s.",
          sum(t_tab$n), n_ext, p_txt(trend_p)), 5.2, 4.16)
doc <- add_fig(doc, 7, "Ligation and Limb Loss by Period of Injury", "Figure7_period.png",
  sprintf("Extremity vascular injuries (n = %d). Error bars are Wilson 95%% CIs. Fisher’s exact test: ligation %s; limb loss %s.",
          n_ext, p_txt(p_lig), p_txt(p_loss)), 5.2, 4.16)

doc <- body_add_break(doc)
doc <- if (STYLE == "elsevier") para(doc, txt("Supplementary material", bold = TRUE), keep = TRUE) else H1(doc, "Supplementary Material")
doc <- apa_table(doc, S1, 1, "Missing Data by Variable", prefix = "Table S",
  note = sprintf("N = %d. Missing values were not imputed.", N), widths = c(3.3, 1.5, 1.5))
doc <- apa_table(doc, S2, 2, "Sensitivity Analyses for Limb Loss", prefix = "Table S",
  note = "*Excludes amputations after primary ligation, following the protocol definition of secondary amputation as amputation after attempted revascularisation. OR = odds ratio; CI = confidence interval.",
  widths = c(2.8, .6, 1.4, 1.5))

print(doc, target = file.path(out_dir, sprintf("GazaPVT_Manuscript_Results_%s.docx", STYLE)))
writexl::write_xlsx(list(Table1 = T1, Table2 = T2, Table3 = T3, Table4 = T4, S1_missing = S1, S2_sensitivity = S2),
                    file.path(out_dir, "GazaPVT_Tables.xlsx"))
cat("\nAll outputs saved in:", normalizePath(out_dir), "\n")
print(T4, n = Inf)

