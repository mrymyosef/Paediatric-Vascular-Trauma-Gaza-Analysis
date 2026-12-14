
# ---- 0. Packages ------------------------------------------------------------
pkgs <- c("readxl", "dplyr", "stringr", "tidyr")
new  <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(new)) install.packages(new)
library(readxl); library(dplyr); library(stringr); library(tidyr)

# ---- 1. Import --------------------------------------------------------------
# Change this path to where the file is on your computer

file_in <- "GazaPVT_Form_Response_last_.xlsx"

file_in <- file.choose()
 
raw <- read_excel(file_in, sheet = "Form Responses 1")



cat("Rows imported:", nrow(raw), " Columns:", ncol(raw), "\n")

# Remove leading/trailing spaces in every text column
df <- raw %>% mutate(across(where(is.character), str_squish))

# Helper: take the number before ")"  e.g. "2) Gunshot" -> 2
code_num <- function(x) as.integer(str_extract(x, "^\\d+"))

# ---- 2. Recode form answers to numeric codes + labelled factors -------------
vlab <- c("Femoral", "Popliteal", "Brachial", "Iliac", "Axillary",
          "Carotid", "Radial/Ulnar", "Tibial", "Truncal/great vessel", "Other")

df <- df %>%
  mutate(
    sex        = factor(code_num(sex_male), 0:1, c("Female", "Male")),
    mechanism  = factor(code_num(mechanism), 1:3, c("Blast", "Gunshot", "Crush")),
    penetrating= factor(code_num(penetrating), 0:1, c("Blunt", "Penetrating")),
    data_source= factor(code_num(data_source), 1:2, c("Contemporaneous", "Retrospective")),
    
    vessel_code_n   = code_num(vessel_code),
    vessel_code2_n  = code_num(vessel_code_2),
    vessel      = factor(vessel_code_n, 1:10, vlab),
    vessel_2    = factor(vessel_code2_n, 1:10, vlab),
    
    artery_vein = factor(code_num(artery_vein), 1:3, c("Artery only", "Vein only", "Artery and vein")),
    vessel_region = factor(code_num(vessel_region), 1:3, c("Extremity", "Torso", "Neck")),
    side        = factor(code_num(side), 0:3, c("N/A", "Left", "Right", "Bilateral")),
    hard_signs  = factor(code_num(hard_signs), 0:1, c("No", "Yes")),
    # "3) Over 24 h" and "3) over 24 h" both become code 3
    t_to_surgery= factor(code_num(t_to_surgery), 1:3, c("<6 h", "6-24 h", ">24 h")),
    mgmt        = factor(code_num(mgmt), 1:4, c("Primary repair", "Interposition graft",
                                                "Shunt only", "Ligation")),
    graft_type  = factor(code_num(graft_type), 0:2, c("None", "Vein", "Prosthetic")),
    fasciotomy  = factor(code_num(fasciotomy), 0:1, c("No", "Yes")),
    ortho_fix   = factor(code_num(ortho_fix), 0:1, c("No", "Yes")),
    limb_salvage= factor(code_num(limb_salvage), c(1, 0, 9),
                         c("Salvaged", "Lost", "N/A (non-limb vessel)")),
    sec_amputation = code_num(sec_amputation),          # 0/1
    mortality      = code_num(mortality)                # 0/1
  ) %>%
  select(-sex_male)

# ---- 3. Body regions --------------------------------------------------------
# Standardise separators ("Abdomen,Extremity" -> "Abdomen, Extremity")
# "Torso" is not a form option: treated as Abdomen (torso vessel cases)
df <- df %>%
  mutate(
    body_regions = str_replace_all(body_regions, "\\s*,\\s*", ", "),
    body_regions = str_replace(body_regions, "^Torso$", "Abdomen"),
    
    reg_head_neck = as.integer(str_detect(body_regions, "Head/neck")),
    reg_chest     = as.integer(str_detect(body_regions, "Chest")),
    reg_abdomen   = as.integer(str_detect(body_regions, "Abdomen")),
    reg_extremity = as.integer(str_detect(body_regions, "Extremity")),
    reg_torso     = as.integer(reg_chest == 1 | reg_abdomen == 1),   # chest and/or abdomen
    
    n_regions  = reg_head_neck + reg_torso + reg_extremity,          # 3 groups
    polytrauma = factor(as.integer(n_regions >= 2), 0:1, c("No", "Yes"))
  )

# ---- 4. Vessel territory for the main table --------------------------------
# Upper = brachial, axillary, radial/ulnar ; Lower = femoral, popliteal, tibial
# Head and neck = carotid ; Abdomen (torso) = iliac + IVC ; Others = the rest
df <- df %>%
  mutate(
    limb = case_when(
      vessel_code_n %in% c(3, 5, 7) ~ "Upper extremity",
      vessel_code_n %in% c(1, 2, 8) ~ "Lower extremity",
      TRUE ~ NA_character_),
    territory = case_when(
      !is.na(limb)                                   ~ limb,
      vessel_code_n == 6                             ~ "Head and neck",
      vessel_code_n == 4 |
        str_detect(str_to_lower(vessel_name), "ivc") ~ "Abdomen (torso)",
      TRUE                                           ~ "Others"),
    territory = factor(territory, c("Upper extremity", "Lower extremity",
                                    "Head and neck", "Abdomen (torso)", "Others"))
  )

# ---- 5. Arterial / venous injury and multiple vessels ----------------------
# n_vessels is NOT used (inconsistent coding). We use artery_vein + vessel_code_2.
df <- df %>%
  mutate(
    arterial_injury = as.integer(artery_vein %in% c("Artery only", "Artery and vein")),
    venous_injury   = as.integer(artery_vein %in% c("Vein only",  "Artery and vein")),
    combined_av     = as.integer(artery_vein == "Artery and vein"),
    multi_vessel    = as.integer(!is.na(vessel_code2_n))   # a second named vessel
  )

# ---- 6. Outcomes and study population flags --------------------------------
df <- df %>%
  mutate(
    extremity_vessel = as.integer(vessel_region == "Extremity"),   # denominator for limb outcomes
    # Protocol definition: secondary amputation = after attempted revascularisation.
    amp_after_ligation = as.integer(sec_amputation == 1 & mgmt == "Ligation"),
    sec_amp_strict     = as.integer(sec_amputation == 1 & mgmt != "Ligation"),
    in_2025            = as.integer(injury_year == 2025)
  )

# ---- 7. Consistency checks (should all print 0) ----------------------------
chk <- function(label, cond) {
  ids <- df$study_id[which(cond)]
  cat(sprintf("%-55s %3d %s\n", label, length(ids),
              if (length(ids)) paste(ids, collapse = ", ") else ""))
}
cat("\n--- Consistency checks ---\n")
chk("Duplicate study_id",                       duplicated(df$study_id))
chk("limb_salvage Lost but sec_amputation = 0", df$limb_salvage == "Lost" & df$sec_amputation == 0)
chk("limb_salvage Salvaged but sec_amputation = 1", df$limb_salvage == "Salvaged" & df$sec_amputation == 1)
chk("Torso/neck vessel with limb_salvage not N/A", df$vessel_region != "Extremity" &
      df$limb_salvage != "N/A (non-limb vessel)")
chk("Graft without graft type",                 df$mgmt == "Interposition graft" & df$graft_type != "Vein" &
      df$graft_type != "Prosthetic")
chk("Graft type given but mgmt not graft",      df$mgmt != "Interposition graft" & df$graft_type %in% c("Vein","Prosthetic"))
chk("Extremity vessel without Extremity region", df$vessel_region == "Extremity" & df$reg_extremity == 0)
chk("Torso vessel without chest/abdomen region", df$vessel_region == "Torso" & df$reg_torso == 0)
chk("Neck vessel without head/neck region",     df$vessel_region == "Neck" & df$reg_head_neck == 0)
chk("Vessel named IVC/vein but coded Artery only",
    str_detect(str_to_lower(coalesce(df$vessel_name, "")), "ivc|vein") & df$artery_vein == "Artery only")
chk("Missing values in key variables",          !complete.cases(df[, c("age_years","sex","mechanism",
                                                                       "vessel","artery_vein","vessel_region","mgmt",
                                                                       "limb_salvage","sec_amputation","mortality")]))

# ---- 8. Quick look ----------------------------------------------------------
cat("\nInjury year:\n");        print(table(df$injury_year))
cat("\nVessel territory:\n");   print(table(df$territory))
cat("\nArtery / vein:\n");      print(table(df$artery_vein))
cat("\nManagement:\n");         print(table(df$mgmt))

# ---- 9. Save ----------------------------------------------------------------
saveRDS(df, "gazapvt_clean.rds")
write.csv(df, "gazapvt_clean.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("\nSaved: gazapvt_clean.rds and gazapvt_clean.csv\n")


