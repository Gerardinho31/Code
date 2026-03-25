# ===================================================================
#
# 🧠 Analyse complète du réseau de collaborations inter-laboratoires
# 
# ===================================================================

rm(list=ls())
setwd("C:/Users/user/Documents/RStudio/data/Cartographie des collaborations intersciences")

#####   1 - Chargements des données ##########
library(dplyr)
library(tidyr)
library(igraph)
library(ggplot2)
library(visNetwork)
library(RColorBrewer) 
library(htmltools) 
library(factoextra) 
library(dendextend) 
library(patchwork) 
library(scales) 
library(tibble)
library(tidyverse)
library(grid)
library(gridBase)
library(ggplotify)
library(stringr)
library(ggtext)
library(gt)

table_noeuds <- read.csv2("Collaborations interlaboratoires - Table des noeuds brutes modifies DC 03.03.2026.csv", sep = ",", stringsAsFactors = FALSE)
table_liens <- read.csv2("Collaborations interlaboratoires - Table des liens brutes modifies DC 03.03.2026.csv", sep = ",", stringsAsFactors = FALSE)

table_noeuds <- table_noeuds %>%
  mutate(
    id = as.character(id),
    pole_de_recherche = na_if(trimws(pole_de_recherche), "")
  )

table_liens <- table_liens %>%
  mutate(
    source = as.character(source),
    target = as.character(target),
    information = na_if(trimws(information), ""),
    label_liens = na_if(trimws(label_liens), "")
  )

#####   2 - Calcul des mesures (Centralités & Participations) #######

# --- Calcul des degrés ---
degre_simple <- table_liens %>%
  filter(!is.na(information)) %>%
  pivot_longer(c(source, target), values_to = "id") %>%
  distinct(id, information) %>%
  count(id, name = "degre_simple")

liens_agreges <- table_liens %>%
  filter(!is.na(information)) %>%
  mutate(
    a = pmin(source, target),
    b = pmax(source, target)
  ) %>%
  distinct(a, b, information) %>%
  count(a, b, name = "weight") %>%
  rename(source = a, target = b)

degre_agreges <- liens_agreges %>%
  pivot_longer(c(source, target), values_to = "id") %>%
  group_by(id) %>%
  summarise(degre_agreges = sum(weight), .groups = "drop")

# --- Création du graphe pour les centralités ---
g <- graph_from_data_frame(liens_agreges, directed = FALSE)
E(g)$weight <- liens_agreges$weight
E(g)$inv_weight <- 1 / E(g)$weight

autres_centralites <- tibble(
  id = V(g)$name,
  closeness = closeness(g, weights = E(g)$inv_weight, normalized = TRUE),
  betweenness = betweenness(g, weights = E(g)$inv_weight, normalized = TRUE),
  eigenvector = eigen_centrality(g, weights = E(g)$weight)$vector
)

# --- Participations aux dispositifs ---
participations <- table_liens %>%
  select(id = source, information, label_liens) %>%
  bind_rows(table_liens %>% select(id = target, information, label_liens)) %>%
  distinct() %>%
  group_by(id, label_liens) %>%
  summarise(n_participation = n(), .groups = "drop") %>%
  pivot_wider(names_from = label_liens,
              values_from = n_participation,
              values_fill = 0,
              names_prefix = "participation_")

# --- Fusion de toutes les mesures dans une table 'centralites' ---
centralites <- tibble(id = V(g)$name) %>%
  left_join(degre_simple, by = "id") %>%
  left_join(degre_agreges, by = "id") %>%
  left_join(autres_centralites, by = "id") %>%
  mutate(across(c(degre_simple, degre_agreges, closeness, betweenness, eigenvector), ~ replace_na(.x, 0)))

cat("\n✓ Table centralites créée :\n")
print(head(centralites, 5))

#### Tableau des centralités (Export Stats) ###
resume_stats_complet <- centralites %>%
  select(-id) %>%
  summarise(across(everything(), list(
    min = ~min(., na.rm = TRUE),
    q1 = ~quantile(., 0.25, na.rm = TRUE),
    median = ~median(., na.rm = TRUE),
    mean = ~mean(., na.rm = TRUE),
    q3 = ~quantile(., 0.75, na.rm = TRUE),
    max = ~max(., na.rm = TRUE)
  )))

tableau_centralite <- resume_stats_complet %>%
  pivot_longer(cols = everything(), names_to = "metrique", values_to = "valeur") %>%
  separate(metrique, into = c("centralite", "statistique"), sep = "_(?=[^_]*$)") %>%
  pivot_wider(names_from = statistique, values_from = valeur) %>%
  select(centralite, min, q1, median, mean, q3, max) %>%
  mutate(across(c(min, q1, median, mean, q3, max), ~ round(., 4))) %>%
  rename("Métrique" = centralite, "Minimum" = min, "Q1 (25%)" = q1, "Médiane" = median, 
         "Moyenne" = mean, "Q3 (75%)" = q3, "Maximum" = max)

cat("\n=== Résumé Statistique des Centralités ===\n")
print(tableau_centralite)

# Export du tableau statistique
write.csv(tableau_centralite, "Tableau_centralites.csv", row.names = FALSE)

# Fusion des données brutes avec les calculs de la Section suivante
table_noeuds_update <- table_noeuds %>%
  left_join(participations, by = "id") %>%
  left_join(centralites, by = "id") %>%
  mutate(
    across(
      where(is.numeric) & !contains("EI"),
      ~ replace_na(.x, 0)
    )
  )

cat("Nombre de lignes :", nrow(table_noeuds_update), "\n")

#####   3 - Typologie des relations ########

# 3.1 - Calcul de la pondération (weight = 1/N)
# Lister tous les participants (source + target) par projet
tous_les_participants <- table_liens %>%
  select(information, labo = source) %>%
  bind_rows(
    table_liens %>% select(information, labo = target)
  )

# Compter les participants uniques (N) par projet
comptage_N <- tous_les_participants %>%
  group_by(information) %>%
  summarise(N = n_distinct(labo))

# Appliquer le poids à la table principale
table_liens_ponderee <- table_liens %>%
  left_join(comptage_N, by = "information") %>%
  mutate(weight = 1 / N)

# 3.2 Typologie (sur la table déjà pondérée)
# MAINTENANT table_noeuds_update EXISTE !
liens_typo <- table_liens_ponderee %>%
  # Jointure pour le pôle Source
  left_join(table_noeuds_update %>% select(id, pole_de_recherche_alt),
            by = c("source" = "id")) %>%
  rename(pole_source = pole_de_recherche_alt) %>%
  
  # Jointure pour le pôle Target
  left_join(table_noeuds_update %>% select(id, pole_de_recherche_alt),
            by = c("target" = "id")) %>%
  rename(pole_target = pole_de_recherche_alt) %>%
  
  # Création de la typologie
  mutate(
    type_relation = case_when(
      is.na(pole_source) | pole_source == "" | is.na(pole_target) | pole_target == "" ~ NA_character_,
      pole_source == "HSHS" & pole_target == "HSHS" ~ "intra_shs",
      pole_source %in% c("HSHS", "DSPEG") & pole_target %in% c("HSHS", "DSPEG") ~ "inter_shs_dspeg",
      (pole_source %in% c("HSHS", "DSPEG") | pole_target %in% c("HSHS", "DSPEG")) ~ "interscience",
      TRUE ~ "interscience_exp"
    )
  )

#####   4 - EI index   #######

EI <- liens_typo %>%
  filter(!is.na(type_relation)) %>%
  pivot_longer(c(source, target), values_to = "id") %>%
  count(id, type_relation) %>%
  pivot_wider(names_from = type_relation, values_from = n, values_fill = 0) %>%
  mutate(
    I = intra_shs + inter_shs_dspeg + interscience_exp,
    E = interscience,
    EI = if_else((I + E) > 0, (E - I) / (E + I), NA_real_)
  ) %>%
  select(id, EI)

moy_EI <- mean(EI$EI, na.rm = TRUE)

EI_moy <- EI %>%
  mutate(
    EI_ecart_moyenne = EI - moy_EI,
    EI_classe = case_when(
      is.na(EI) ~ NA_character_,
      EI_ecart_moyenne >= 0.20 ~ "Très au dessus de la moyenne",
      EI_ecart_moyenne >= 0.00 ~ "Plutôt au dessus de la moyenne",
      EI_ecart_moyenne >= -0.20 ~ "Plutôt au dessous de la moyenne",
      TRUE ~ "Très au dessous de la moyenne"
    )
  )


# On met à jour table_noeuds_update avec les données EI calculées en Section 4
table_noeuds_update <- table_noeuds_update %>%
  left_join(EI_moy, by = "id")

cat("\n✓ table_noeuds_update FINAL créée :\n")
cat("Nombre de lignes :", nrow(table_noeuds_update), "\n")
cat("Nombre d'IDs uniques :", n_distinct(table_noeuds_update$id), "\n")

# Fusion table des liens finale
table_liens_update <- liens_typo %>%
  distinct(source, target, information, weight, type_relation, .keep_all = TRUE)

# Ecriture des fichiers
write.csv(table_noeuds_update, "table_noeuds_update.csv", row.names = FALSE)
write.csv(table_liens_update, "table_liens_update.csv", row.names = FALSE)


#####   5 - Définition des palettes de couleurs ####
pole_colors <- c(
  "HSHS" = "#FFD92F", "DSPEG" = "#FF7F00", "MST2I" = "#4292C6",
  "BABS" = "#33a02c", "UPEE" = "#ab29e7", "SDM" = "#e611d0", "autres" = "#DDDDDD"
)

participation_colors <- c(
  "participation_Projet_TIRIS" = "#33a02c",
  "participation_Projet_MSHS_T" = "#1f78b4",
  "participation_Projet_Defis_Cles" = "#e31a1c"
)

stats_colors <- c(
  "Projets MSHS-T" = "#1f78b4", "Projets TIRIS" = "#33a02c",
  "Projets Défis-clés" = "#e31a1c", "Nombre de collaborations" = "#28E2E5",
  "Participations aux projets" = "#2297E6", "EI Index" = "#fdbf6f", "Moyenne EI" = "#a6cee3"
)

type_colors <- c(
  "intra_shs" = "#FFD92F", "inter_shs_dspeg" = "#FF7F00",
  "interscience" = "#E7298A", "interscience_exp" = "#e31a1c", "type_NA" = "#bbbbbb"
)

# Application des couleurs aux tables principales
table_noeuds_update <- table_noeuds_update %>%
  mutate(
    pole_clean = if_else(pole_de_recherche_alt %in% names(pole_colors), pole_de_recherche_alt, "autres"),
    color_pole = pole_colors[pole_clean]
  )

table_liens_update <- table_liens_update %>%
  mutate(
    type_relation_clean = if_else(is.na(type_relation) | type_relation == "", "type_NA", type_relation),
    color_relation = type_colors[type_relation_clean]
  )

# Création des légendes
legend_poles <- data.frame(
  label = factor(names(pole_colors), levels = names(pole_colors)),
  color = unname(pole_colors), stringsAsFactors = FALSE
)

legend_types <- data.frame(
  label = factor(names(type_colors), levels = names(type_colors)),
  color = unname(type_colors), stringsAsFactors = FALSE
)

cat("✓ Palettes de couleurs définies\n")

#####   6 - Analyse des types de relations par laboratoires ############

# Top 10 des labos qui ont le plus de collaborations
table_noeuds_update %>%
  filter(!is.na(degre_agreges)) %>%
  slice_max(degre_agreges, n = 10) %>%
  ggplot(aes(x = reorder(label, degre_agreges), y = degre_agreges)) +
  geom_col(fill = "steelblue") + coord_flip() +
  labs(title = "Top 10 des laboratoires qui collaborent le plus", x = NULL, y = "Nombre de participations") +
  theme_minimal()

# Compter le nombre des différents types de relation
niveaux_ordres <- c("intra_shs", "inter_shs_dspeg", "interscience", "interscience_exp", "type_NA")

table_relations <- table_liens_update %>%
  mutate(type_relation = factor(type_relation_clean, levels = niveaux_ordres)) %>%
  count(type_relation, sort = TRUE)

ggplot(table_relations, aes(x = type_relation, y = n, fill = type_relation)) +
  geom_bar(stat = "identity") +
  labs(title = "Nombre de relations par type", x = "Type de relation", y = "Nombre") +
  theme_minimal() + scale_fill_manual(values = type_colors)

# Fusionner les données des laboratoires et des liens pour table_final
relations_par_labo <- bind_rows(
  table_liens_update %>% select(source, type_relation_clean, information) %>% rename(labo = source),
  table_liens_update %>% select(target, type_relation_clean, information) %>% rename(labo = target)
) %>%
  distinct(labo, type_relation_clean, information) %>%
  count(labo, type_relation_clean, name = "n_relations") %>%
  pivot_wider(names_from = type_relation_clean, values_from = n_relations, values_fill = 0)

# Intégration dans table_noeuds_update (EVITER table_final séparé)
table_noeuds_update <- table_noeuds_update %>%
  left_join(relations_par_labo, by = c("id" = "labo")) %>%
  mutate(across(all_of(names(type_colors)), ~ replace_na(.x, 0)))

# Calcul du total des relations
table_noeuds_update <- table_noeuds_update %>%
  mutate(total_relations = rowSums(select(., all_of(names(type_colors))), na.rm = TRUE))

cat("✓ table_noeuds_update enrichie avec les types de relations\n")

#####   7 - Histogrammes des relations (Global vs MSHS-T + TIRIS) #####

# Table des relations TOUS les projets
table_relations_tous <- table_liens_update %>%
  count(type_relation_clean, name = "n") %>%
  rename(type_relation = type_relation_clean) %>%
  mutate(type_relation = factor(type_relation, levels = niveaux_ordres))

# Table des relations MSHS-T + TIRIS seulement
table_relations_mshs_tiris <- table_liens_update %>%
  filter(label_liens %in% c("Projet_MSHS_T", "Projet_TIRIS")) %>%
  count(type_relation_clean, name = "n") %>%
  rename(type_relation = type_relation_clean) %>%
  mutate(type_relation = factor(type_relation, levels = niveaux_ordres))

# Histogramme 1 : TOUS les projets
g1 <- ggplot(table_relations_tous, aes(x = type_relation, y = n, fill = type_relation)) +
  geom_bar(stat = "identity") + geom_text(aes(label = n), vjust = -0.5, fontface = "bold", size = 3) +
  labs(title = "Type de relations - TOUS les projets", x = "Type de relation", y = "Nombre de relations") +
  theme_minimal() + scale_fill_manual(values = type_colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), legend.position = "none")

# Histogramme 2 : MSHS-T + TIRIS seulement
g2 <- ggplot(table_relations_mshs_tiris, aes(x = type_relation, y = n, fill = type_relation)) +
  geom_bar(stat = "identity") + geom_text(aes(label = n), vjust = -0.5, fontface = "bold", size = 3) +
  labs(title = "Type de relations - MSHS-T + TIRIS", x = "Type de relation", y = "Nombre de relations") +
  theme_minimal() + scale_fill_manual(values = type_colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), legend.position = "none")

# Assembler côte à côte
comparaison_histogrammes <- g1 | g2 +
  plot_annotation(title = "Comparaison des types de relations",
                  theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)))

print(comparaison_histogrammes)
ggsave("Comparaison_Types_Relations.png", comparaison_histogrammes, width = 14, height = 6, dpi = 300)

#####   8 - Visualisation des types et projets par laboratoires ####

# Filtrage de la table principale
table_final_filtered <- table_noeuds_update %>%
  filter(!(intra_shs == 0 & inter_shs_dspeg == 0 & interscience == 0 & interscience_exp == 0)) %>%
  filter(id >= "UR001" & id <= "UR150")

# Préparation des données pour le graphique (format long)
colonnes_relations <- c("intra_shs", "inter_shs_dspeg", "interscience", "interscience_exp")
table_graph <- table_final_filtered %>%
  pivot_longer(cols = all_of(colonnes_relations), names_to = "type_relation", values_to = "volume") %>%
  filter(!is.na(volume) & volume > 0) %>%
  mutate(type_relation = factor(type_relation, levels = colonnes_relations))

# Vecteur de couleurs pour l'axe X
infos_axes <- table_graph %>%
  distinct(label, pole_de_recherche) %>%
  arrange(label) %>%
  mutate(couleur_pole = pole_colors[pole_de_recherche])

vecteur_couleurs_labos <- infos_axes$couleur_pole

# GRAPHIQUE 1 : Types de relations
ggplot(table_graph, aes(x = label, y = volume, fill = type_relation)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Types de relations par laboratoire (UR001-UR150)", x = "Laboratoire", y = "Nombre de relations", fill = "Type de relation") +
  scale_fill_manual(values = type_colors) + theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8, face = "bold"),
        axis.text.y = element_text(size = 10), legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_line(color = "grey90"))


# GRAPHIQUE 2 : Participations aux dispositifs
table_participation <- table_noeuds_update %>%
  filter(id >= "UR001" & id <= "UR150") %>%
  mutate(total_participations = participation_Projet_MSHS_T + participation_Projet_TIRIS + participation_Projet_Defis_Cles) %>%
  filter(total_participations > 0)

colonnes_participation <- c("participation_Projet_MSHS_T", "participation_Projet_TIRIS", "participation_Projet_Defis_Cles")

table_graph_participation <- table_participation %>%
  pivot_longer(cols = all_of(colonnes_participation), names_to = "type_participation", values_to = "volume") %>%
  filter(!is.na(volume) & volume > 0)

infos_axes_part <- table_participation %>%
  distinct(label, pole_de_recherche) %>%
  arrange(label) %>%
  mutate(couleur_pole = pole_colors[pole_de_recherche])

vecteur_couleurs_part <- infos_axes_part$couleur_pole

ggplot(table_graph_participation, aes(x = label, y = volume, fill = type_participation)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Participations aux projets par laboratoire (UR001-UR150)", x = "Laboratoire", y = "Nombre de participations", fill = "Type de dispositif") +
  scale_fill_manual(values = participation_colors,
                    labels = c("participation_Projet_MSHS_T" = "Projet MSHS-T", "participation_Projet_TIRIS" = "Projet TIRIS", "participation_Projet_Defis_Cles" = "Projet Défis Clés")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8, face = "bold"),
        axis.text.y = element_text(size = 10), legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_line(color = "grey90"))

#####   9 - Analyse des combinaisons de participation aux projets #####

table_participations_labos <- table_liens_update %>%
  pivot_longer(cols = c(source, target), names_to = "position", values_to = "labo_id") %>%
  select(labo_id, label_liens) %>%
  distinct(labo_id, label_liens) %>%
  mutate(
    has_MSHS_T = ifelse(label_liens == "Projet_MSHS_T", 1, 0),
    has_TIRIS = ifelse(label_liens == "Projet_TIRIS", 1, 0),
    has_Defis = ifelse(label_liens == "Projet_Defis_Cles", 1, 0)
  ) %>%
  group_by(labo_id) %>%
  summarise(has_MSHS_T = max(has_MSHS_T), has_TIRIS = max(has_TIRIS), has_Defis = max(has_Defis), .groups = "drop") %>%
  mutate(
    nb_projets = has_MSHS_T + has_TIRIS + has_Defis,
    combinaison = case_when(
      nb_projets == 3 ~ "3 projets (MSHS-T + TIRIS + Défis)",
      has_MSHS_T == 1 & has_TIRIS == 1 & has_Defis == 0 ~ "MSHS-T + TIRIS",
      has_MSHS_T == 1 & has_TIRIS == 0 & has_Defis == 1 ~ "MSHS-T + Défis",
      has_MSHS_T == 0 & has_TIRIS == 1 & has_Defis == 1 ~ "TIRIS + Défis",
      TRUE ~ "Un seul projet"
    )
  ) %>%
  left_join(table_noeuds_update %>% select(id, label, pole_de_recherche, degre_simple), by = c("labo_id" = "id"))

cat("Laboratoires par combinaison de projets:\n")
print(table_participations_labos %>% count(combinaison))

# G1 : TOP des labos qui participent aux 3 projets
g1_top_3projets <- table_participations_labos %>%
  filter(combinaison == "3 projets (MSHS-T + TIRIS + Défis)") %>%
  arrange(desc(degre_simple)) %>%
  ggplot(aes(x = reorder(label, degre_simple), y = degre_simple, fill = pole_de_recherche)) +
  geom_col() + coord_flip() + scale_fill_manual(values = pole_colors, name = "Pôle de recherche") +
  theme_minimal() +
  labs(title = "MSHS-T + TIRIS + Défis", x = NULL, y = "Nombre de collaborations",
       subtitle = paste0("n = ", nrow(table_participations_labos %>% filter(combinaison == "3 projets (MSHS-T + TIRIS + Défis)")))) +
  theme(plot.title = element_text(size = 11, face = "bold"), plot.subtitle = element_text(size = 9, color = "grey40"))

# G2 : TOP 20 MSHS-T + TIRIS
g2_top_mshs_tiris <- table_participations_labos %>%
  filter(combinaison == "MSHS-T + TIRIS") %>%
  slice_max(degre_simple, n = 20, with_ties = FALSE) %>%
  ggplot(aes(x = reorder(label, degre_simple), y = degre_simple, fill = pole_de_recherche)) +
  geom_col() + coord_flip() + scale_fill_manual(values = pole_colors, name = "Pôle de recherche") +
  theme_minimal() +
  labs(title = "MSHS-T + TIRIS", x = NULL, y = "Nombre de collaborations",
       subtitle = paste0("n = ", nrow(table_participations_labos %>% filter(combinaison == "MSHS-T + TIRIS")))) +
  theme(plot.title = element_text(size = 11, face = "bold"), plot.subtitle = element_text(size = 9, color = "grey40"))

# G3 : TOP 20 MSHS-T + Défis
g3_top_mshs_defis <- table_participations_labos %>%
  filter(combinaison == "MSHS-T + Défis") %>%
  slice_max(degre_simple, n = 20, with_ties = FALSE) %>%
  ggplot(aes(x = reorder(label, degre_simple), y = degre_simple, fill = pole_de_recherche)) +
  geom_col() + coord_flip() + scale_fill_manual(values = pole_colors, name = "Pôle de recherche") +
  theme_minimal() +
  labs(title = "MSHS-T + Défis", x = NULL, y = "Nombre de collaborations",
       subtitle = paste0("n = ", nrow(table_participations_labos %>% filter(combinaison == "MSHS-T + Défis")))) +
  theme(plot.title = element_text(size = 11, face = "bold"), plot.subtitle = element_text(size = 9, color = "grey40"))

# G4 : TOP 20 TIRIS + Défis
g4_top_tiris_defis <- table_participations_labos %>%
  filter(combinaison == "TIRIS + Défis") %>%
  slice_max(degre_simple, n = 20, with_ties = FALSE) %>%
  ggplot(aes(x = reorder(label, degre_simple), y = degre_simple, fill = pole_de_recherche)) +
  geom_col() + coord_flip() + scale_fill_manual(values = pole_colors, name = "Pôle de recherche") +
  theme_minimal() +
  labs(title = "TIRIS + Défis", x = NULL, y = "Nombre de collaborations",
       subtitle = paste0("n = ", nrow(table_participations_labos %>% filter(combinaison == "TIRIS + Défis")))) +
  theme(plot.title = element_text(size = 11, face = "bold"), plot.subtitle = element_text(size = 9, color = "grey40"))

# Assemblage
library(cowplot)
legend_commune <- get_legend(g1_top_3projets + theme(legend.position = "bottom", legend.box = "horizontal"))

g1_sans_legende <- g1_top_3projets + theme(legend.position = "none")
g2_sans_legende <- g2_top_mshs_tiris + theme(legend.position = "none")
g3_sans_legende <- g3_top_mshs_defis + theme(legend.position = "none")
g4_sans_legende <- g4_top_tiris_defis + theme(legend.position = "none")

planche_combinaisons <- (g1_sans_legende | g2_sans_legende) / (g3_sans_legende | g4_sans_legende) /
  legend_commune + plot_layout(heights = c(1, 1, 0.1)) +
  plot_annotation(title = 'Laboratoires qui participent aux différents projets',
                  subtitle = 'Combinaisons des différentes participations',
                  theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
                                plot.subtitle = element_text(size = 12, hjust = 0.5)))

print(planche_combinaisons)
ggsave("Planche_Combinaisons_Projets.png", planche_combinaisons, width = 16, height = 12, dpi = 300)

# Résumé des participations
resume_participations <- table_participations_labos %>%
  group_by(combinaison) %>%
  summarise(nombre_labos = n(), collaborations_moyennes = round(mean(degre_simple, na.rm = TRUE), 2),
            collaborations_max = max(degre_simple, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(nombre_labos))

print(resume_participations)
write.csv(resume_participations, "Resume_Participations_Projets.csv", row.names = FALSE)
write.csv(table_participations_labos, "Detail_Participations_Labos.csv", row.names = FALSE)

#####   10 - Visualisation du réseau avec VisNetwork  #####

nodes_vis <- table_noeuds_update %>%
  mutate(id = as.character(id), label = label, value = degre_simple, color = pole_colors) %>%
  select(id, label, value, color)

edges_vis <- table_liens_update %>%
  filter(!is.na(type_relation)) %>%
  mutate(from = as.character(source), to = as.character(target), value = weight, color = color_relation) %>%
  select(from, to, value, color)

connected_ids <- unique(c(edges_vis$from, edges_vis$to))
nodes_vis_filter <- nodes_vis %>% filter(id %in% connected_ids)

visNetwork(nodes_vis_filter, edges_vis, main = "Graphe des relations inter-laboratoires par projets") %>%
  visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE), nodesIdSelection = TRUE) %>%
  visPhysics(solver = "forceAtlas2Based", stabilization = TRUE) %>%
  visLegend(addNodes = legend_poles, addEdges = legend_types, useGroups = FALSE, position = "right", width = 0.25, ncol = 2,
            main = list(text = "Légende", style = "font-family:Arial;font-weight:bold;font-size:18px;"))

# Export HTML
library(htmlwidgets)
saveWidget(
  visNetwork(nodes_vis_filter, edges_vis, main = "Graphe des relations inter-laboratoires par projets") %>%
    visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
    visPhysics(solver = "forceAtlas2Based"),
  file = "graphe_interlaboratoires_projets.html", selfcontained = TRUE
)

#####   11 - Visualisation du réseau global   #####

# Variables à modifier pour changer tout le graphe d'un coup
type_projet <- c("Projet_MSHS_T", "Projet_TIRIS","Projet_Defis_Cles") # "Projet_MSHS_T", "Projet_TIRIS","Projet_Defis_Cles"
# poles_a_garder  <- c("HSHS", "DSPEG") # Ou c("HSHS", "DSPEG")
metrique_taille <- "degre_simple" # "degre_simple", "degre_agrege", "betweenness"

edges_vis_subset <- table_liens_update %>%
  filter(label_liens %in% type_projet) %>%
  filter(!is.na(type_relation)) %>%
  mutate(from = as.character(source), to = as.character(target), value = weight, color = color_relation) %>%
  select(from, to, value, color)

connected_ids_subset <- unique(c(edges_vis_subset$from, edges_vis_subset$to))
nodes_vis_subset <- table_noeuds_update %>%
  filter(as.character(id) %in% connected_ids_subset) %>%
  mutate(id = as.character(id), label = label, value = degre_simple, color = color_pole) %>%
  select(id, label, value, color)

vis_final <- visNetwork(nodes_vis_subset, edges_vis_subset, main = "Réseau des collaborations globales") %>%
  visNodes(scaling = list(min = 15, max = 50), font = list(size = 22, color = "black", strokeWidth = 3, strokeColor = "white")) %>%
  visEdges(smooth = list(type = "continuous"), scaling = list(min = 1, max = 10)) %>%
  visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE), nodesIdSelection = TRUE) %>%
  visLegend(addNodes = legend_poles, addEdges = legend_types, useGroups = FALSE, position = "right", width = 0.25, ncol = 2,
            main = list(text = "Légende", style = "font-family:Arial;font-weight:bold;font-size:18px;")) %>%
  visPhysics(solver = "forceAtlas2Based", stabilization = TRUE)

vis_final

saveWidget(
  visNetwork(vis_final, main = "Graphe MSHS-T et TIRIS") %>%
    visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
    visPhysics(solver = "forceAtlas2Based"),
  file = "graphe_interlaboratoires_global.html", selfcontained = TRUE
)

#####   12 - Visualisation du réseau SHS avec ggplot  ######

# 1. PARAMÈTRES DE STYLE & FILTRES #
# Variables à modifier pour changer tout le graphe d'un coup
poles_a_garder  <- c("HSHS", "DSPEG") # Ou c("HSHS", "DSPEG")
metrique_taille <- "degre_simple" # "degre_simple", "degre_agrege", "betweenness"
nom_fichier_out <- "Reseau_HSHS_Final.png"

# Palette de couleurs des liens
type_colors <- c(
  "intra_shs"       = "#FFD92F",
  "inter_shs_dspeg" = "#FF7F00",
  "interscience"    = "#E7298A",
  "interscience_exp"= "#e31a1c"
)

# 2. PRÉPARATION DES DONNÉES #
# Filtrage des liens
liens_filtres <- liens_typo %>%
  filter(pole_source %in% poles_a_garder | pole_target %in% poles_a_garder)

# Création de l'objet igraph
g_shs <- graph_from_data_frame(d = liens_filtres, directed = FALSE)
g_shs <- delete_vertices(g_shs, degree(g_shs) == 0)

# Calcul des métriques
V(g_shs)$degre       <- degree(g_shs)
V(g_shs)$agrege      <- strength(g_shs)
V(g_shs)$betweenness <- betweenness(g_shs, normalized = TRUE)

# Attribution de la taille choisie
V(g_shs)$taille <- switch(metrique_taille,
                          "degre_simple" = V(g_shs)$degre,
                          "degre_agrege" = V(g_shs)$agrege,
                          "betweenness"  = V(g_shs)$betweenness,
                          V(g_shs)$degre)

# 3. SPATIALISATION (LAYOUT) #
# Positionnement des nœuds (Force-directed)
layout_pts <- layout_with_graphopt(g_shs, charge = 0.05, spring.length = 50)

# Création du dataframe de positionnement
df_nodes <- data.frame(
  name   = V(g_shs)$name,
  x      = layout_pts[, 1],
  y      = layout_pts[, 2],
  taille = V(g_shs)$taille
) %>%
  left_join(table_noeuds_update %>% 
              select(id, label, pole_de_recherche, panel_disciplinaire), 
            by = c("name" = "id")) %>%
  filter(pole_de_recherche %in% poles_a_garder)

# Création du dataframe des liens (arêtes)
df_edges <- liens_filtres %>%
  left_join(df_nodes %>% select(name, x, y), by = c("source" = "name")) %>%
  rename(x_from = x, y_from = y) %>%
  left_join(df_nodes %>% select(name, x, y), by = c("target" = "name")) %>%
  rename(x_to = x, y_to = y) %>%
  filter(!is.na(x_from) & !is.na(x_to))

# 4. VISUALISATION GGPLOT2 #
plot_final <- ggplot() +
  # Dessin des liens
  geom_segment(data = df_edges,
               aes(x = x_from, y = y_from, xend = x_to, yend = y_to, colour = type_relation),
               alpha = 0.5, linewidth = 0.8) +
  
  # Dessin des nœuds
  geom_point(data = df_nodes,
             aes(x = x, y = y, size = taille, fill = panel_disciplinaire),
             shape = 21, color = "black", stroke = 0.2, alpha = 0.9) +
  
  # Labels
  geom_text(data = df_nodes,
            aes(x = x, y = y, label = label), 
            size = 3, vjust = 1.8, check_overlap = TRUE) +
  
  # Échelles
  scale_size_continuous(range = c(3, 12), name = "Intensité") +
  scale_colour_manual(name = "Lien", values = type_colors) +
  scale_fill_manual(
    name = "Panel SHS",
    values = c("SHS1 Marchés et organisations" = "#1f78b4",
               "SHS2 Normes, Institutions et comportements sociaux" = "#e31a1c",
               "SHS3 Espaces, environnement et sociétés" = "#b2df8a",
               "SHS4 Esprit humain, langage, éducation" = "#E7298A",
               "SHS5 Langues, textes, arts et cultures" = "#fb9a99",
               "SHS6 Mondes anciens et contemporains" = "#fdbf6f"),
    labels = c("SHS1", "SHS2", "SHS3", "SHS4", "SHS5", "SHS6")
  ) +
  
  # Titre et Thème
  ggtitle(paste0("Réseau ", paste(poles_a_garder, collapse=" & "), " (", metrique_taille, ")")) +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 15)),
    legend.position = "bottom",
    legend.box      = "horizontal",
    legend.spacing.x = unit(0.5, "cm"),
    plot.margin     = margin(20, 20, 20, 20)
  ) +
  
  # Configuration Légende (Compacte)
  guides(
    fill   = guide_legend(override.aes = list(size = 4), ncol = 3, order = 1),
    colour = guide_legend(ncol = 2, order = 2),
    size   = guide_legend(ncol = 3, order = 3)
  )

# 5. EXPORT #
print(plot_final)
ggsave(nom_fichier_out, plot = plot_final, width = 14, height = 11, dpi = 300)

#####   13 - Visualisation du réseau SHS avec VisNetwork      ##########

# 1. PARAMÈTRES DE STYLE & FILTRES #
# Variables à modifier pour changer tout le graphe d'un coup
type_projet <- c("Projet_MSHS_T", "Projet_TIRIS","Projet_Defis_Cles") # "Projet_MSHS_T", "Projet_TIRIS","Projet_Defis_Cles"
poles_a_garder  <- c("HSHS", "DSPEG") # Ou c("HSHS", "DSPEG")
metrique_taille <- "degre_simple" # "degre_simple", "degre_agrege", "betweenness"

# Filtrage des liens (Edges)
edges_vis <- table_liens_update %>%
  # 1. Filtre sur les identifiants de labos (source et target)
  filter(source >= "UR001" & source <= "UR149") %>%
  filter(target >= "UR001" & target <= "UR149") %>%
  # 2. Filtre sur les types de projets
  filter(label_liens %in% type_projet) %>%
  # 3. Filtre sur les pôles
  filter(pole_source %in% poles_a_garder & pole_target %in% poles_a_garder) %>%
  filter(!is.na(type_relation)) %>%
  mutate(
    from  = as.character(source),
    to    = as.character(target),
    value = weight,
    color = color_relation
  ) %>%
  select(from, to, value, color)

# Filtrage des noeuds (uniquement ceux qui ont des liens)
connected_ids <- unique(c(edges_vis$from, edges_vis$to))

# 1. Définition de la palette par Panel SHS
panel_colors <- c(
  "SHS1 Marchés et organisations" = "#1f78b4",
  "SHS2 Normes, Institutions et comportements sociaux" = "#e31a1c",
  "SHS3 Espaces, environnement et sociétés" = "#b2df8a",
  "SHS4 Esprit humain, langage, éducation" = "#E7298A",
  "SHS5 Langues, textes, arts et cultures" = "#fb9a99",
  "SHS6 Mondes anciens et contemporains" = "#fdbf6f"
)

# 2. Préparation des noeuds avec la nouvelle couleur
nodes_vis <- table_noeuds_update %>%
  filter(as.character(id) %in% connected_ids) %>%
  mutate(
    id = as.character(id),
    label = label,
    value = degre_simple,
    # On attribue la couleur en fonction du panel_disciplinaire
    # Si le panel n'est pas dans la liste (ex: DSPEG pur), on met une couleur par défaut
    color = panel_colors[panel_disciplinaire]
  ) %>%
  mutate(color = ifelse(is.na(color), "#DDDDDD", color)) %>% # Gris pour les "hors panel"
  select(id, label, value, color, panel_disciplinaire)

# 3. Mise à jour de la légende pour les Panels
legend_panels <- data.frame(
  label = c("SHS1", "SHS2", "SHS3", "SHS4", "SHS5", "SHS6"),
  color = as.character(panel_colors),
  shape = "dot"
)

# 4. Visualisation
vis_final <- visNetwork(nodes_vis, edges_vis, 
                        main = "Collaborations par Panels Disciplinaires SHS") %>%
  visNodes(
    scaling = list(min = 10, max = 30),
    font = list(size = 22, color = "black", strokeWidth = 3, strokeColor = "white")
  ) %>%
  visEdges(
    smooth = list(type = "continuous"),
    scaling = list(min = 1, max = 10)
  ) %>%
  visOptions(
    highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
    nodesIdSelection = TRUE
  ) %>%
  visLegend(
    addNodes = legend_panels, # On utilise la nouvelle légende des panels
    addEdges = legend_types, 
    useGroups = FALSE, 
    position = "right", 
    width = 0.2
  ) %>%
  visPhysics(solver = "forceAtlas2Based", stabilization = TRUE)

vis_final

# Export du graphe en html
library(htmlwidgets)

saveWidget(
  visNetwork(vis_final,
             main = "Graphe des relations inter-laboratoires des laboratoires HSHS et DSPEG") %>%
    visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
    visPhysics(solver = "forceAtlas2Based"),
  
  file = "graphe_interlaboratoires_HSHS et DSPEG.html",
  selfcontained = TRUE
)

# Conversion en pdf
library(webshot2)

webshot(
  "graphe_interlaboratoires_HSHS et DSPEG.html",
  file = "graphe_interlaboratoires_HSHS et DSPEG.pdf",
  vwidth = 1000,
  vheight = 1000,
  zoom = 2
)

# Export en pdf (ou jpeg car svg ne marche pas)
webshot(
  "graphe_interlaboratoires_HSHS et DSPEG.html",
  file = "graphe_interlaboratoires_projets_HSHS et DSPEG.jpeg",
  vwidth = 1000,
  vheight = 1000,
  zoom = 2
)

#####   14 - Comparaison des indicateurs réseaux par projets #####

projets <- list(
  "Projets MSHS-T"          = c("Projet_MSHS_T"),
  "Projets TIRIS"           = c("Projet_TIRIS"),
  "Projets Défis-clés"      = c("Projet_Defis_Cles"),
  "Projets MSHS-T et TIRIS" = c("Projet_MSHS_T", "Projet_TIRIS"),
  "Ensemble des 3 projets"  = c("Projet_MSHS_T", "Projet_TIRIS", "Projet_Defis_Cles")
)

calculer_stats_reseau <- function(labels_projets) {
  liens_tmp <- table_liens_update %>%
    filter(label_liens %in% labels_projets) %>%
    filter(!is.na(source), !is.na(target))
  if(nrow(liens_tmp) == 0) return(NULL)
  g <- graph_from_data_frame(d = liens_tmp, directed = FALSE)
  g <- delete_vertices(g, degree(g) == 0)
  res <- c(
    "Nb_Laboratoires"   = vcount(g),
    "Nb_Collaborations" = ecount(g),
    "Densité"           = round(edge_density(g), 4),
    "Nb_Composantes"    = count_components(g),
    "Diamètre"          = diameter(g),
    "Degré_Moyen"       = round(mean(degree(g)), 2),
    "Centralisation"    = round(centr_degree(g, mode = "all")$centralization, 3)
  )
  return(res)
}

resultats_liste <- list()
for (nom in names(projets)) {
  stats <- calculer_stats_reseau(projets[[nom]])
  if(!is.null(stats)) { resultats_liste[[nom]] <- as.data.frame(t(stats)) }
}

tableau_comparatif <- bind_rows(resultats_liste, .id = "Projets")
write.csv2(tableau_comparatif, "Comparaison_Indicateurs_Reseaux_Final.csv", row.names = FALSE)
print(tableau_comparatif)

library(gt)
tableau_gt <- tableau_comparatif %>% gt() %>%
  tab_header(title = "Comparaison des différents dispositifs", subtitle = "Taille et mesures") %>%
  tab_style(style = cell_text(weight = "bold", color = "white"), locations = cells_column_labels()) %>%
  tab_options(column_labels.background.color = "#333333", table.font.size = "12px")

gtsave(tableau_gt, "Tableau_comparatif_par_projets.html")
gtsave(tableau_gt, "Tableau_comparatif_par_projets.pdf")

#####   15 - Analyse des isolats    ####

table_analyse_base <- table_noeuds_update %>% filter(id >= "UR001" & id <= "UR150")
ids_presents_dans_liens <- unique(c(edges_vis$from, edges_vis$to))

isolats <- table_analyse_base %>% filter(!as.character(id) %in% ids_presents_dans_liens)
unites_connectees <- table_analyse_base %>% filter(as.character(id) %in% ids_presents_dans_liens)

cat("Nombre total d'unités (UR001-UR150):", nrow(table_analyse_base), "\n")
cat("Nombre d'isolats:", nrow(isolats), "\n")
cat("Pourcentage d'isolats:", round(nrow(isolats)/nrow(table_analyse_base)*100, 2), "%\n")

comparaison_poles <- bind_rows(
  unites_connectees %>% count(pole_de_recherche) %>% mutate(statut = "Connectés"),
  isolats %>% count(pole_de_recherche) %>% mutate(statut = "Isolats")
) %>%
  pivot_wider(names_from = statut, values_from = n, values_fill = 0) %>%
  mutate(Total = Connectés + Isolats, Pct_isolats = round(Isolats / Total * 100, 2)) %>%
  arrange(desc(Pct_isolats))

print(comparaison_poles)

ggplot(comparaison_poles, aes(x = reorder(pole_de_recherche, -Pct_isolats))) +
  geom_col(aes(y = Total), fill = "red", alpha = 0.5) +
  geom_col(aes(y = Isolats), fill = "lightgray", alpha = 0.7) +
  geom_text(aes(y = Total, label = paste0(Pct_isolats, "%")), vjust = -0.5, size = 3) +
  labs(title = "Unités isolées par pôle de recherche", x = "Pôle de recherche", y = "Nombre d'unités",
       subtitle = "Barres grises = UR isolats, Barres rouges = UR connectés") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

write.csv(isolats, "analyse_isolats.csv", row.names = FALSE)

#####   16 - Classification hiérarchique (Dendrogramme) #####

relations_dendro <- table_liens_update %>%
  filter(!is.na(source), !is.na(target)) %>%
  filter(source >= "UR001" & source <= "UR149") %>%
  filter(target >= "UR001" & target <= "UR149") %>%
  select(source, target, weight)

all_labs <- sort(unique(c(relations_dendro$source, relations_dendro$target)))

mat_adj <- matrix(0, nrow = length(all_labs), ncol = length(all_labs), dimnames = list(all_labs, all_labs))
for (i in seq_len(nrow(relations_dendro))) {
  s <- relations_dendro$source[i]; t <- relations_dendro$target[i]; w <- relations_dendro$weight[i]
  mat_adj[s, t] <- mat_adj[s, t] + w
  mat_adj[t, s] <- mat_adj[t, s] + w
}

deg <- rowSums(mat_adj)
mat_adj <- mat_adj[deg > 0, deg > 0]
mat_dist <- max(mat_adj) - mat_adj
diag(mat_dist) <- 0

hc_labs <- hclust(as.dist(mat_dist), method = "ward.D2")
dendro_labs <- as.dendrogram(hc_labs)

labels_lookup <- table_noeuds_update %>%
  filter(id %in% labels(dendro_labs)) %>%
  select(id, label) %>% deframe()

labels(dendro_labs) <- labels_lookup[labels(dendro_labs)]

pole_colors_dendro <- c(
  "HSHS" = "#FFD92F", "DSPEG" = "#FF7F00", "MST2I" = "#4292C6",
  "BABS" = "#33a02c", "UPEE" = "#ab29e7", "SDM" = "#e611d0", "autres" = "#DDDDDD"
)

poles_info <- table_noeuds_update %>%
  filter(label %in% labels(dendro_labs)) %>%
  select(label, pole_de_recherche)

label_colors <- pole_colors_dendro[poles_info$pole_de_recherche[match(labels(dendro_labs), poles_info$label)]]
label_colors[is.na(label_colors)] <- pole_colors_dendro["autres"]

dendro_colored <- dendro_labs %>%
  set("labels_colors", label_colors) %>%
  set("labels_cex", 0.7)

dendrogramme <- png("Dendrogramme_Laboratoires_149.png", width = 1600, height = 1000, res = 150)
layout(matrix(c(1, 2), nrow = 1), widths = c(0.8, 0.2))
par(mar = c(10, 4, 4, 2))
plot(dendro_colored, main = "Classification hiérarchique (UR001-UR149)", ylab = "Distance (Ward.D2)", leaflab = "perpendicular")
rect.hclust(hc_labs, k = 5, border = "red")
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = names(pole_colors_dendro), col = pole_colors_dendro, pch = 19, title = "Pôles", bty = "n")
dev.off()

# Extraction des clusters
groupes_numeros <- cutree(hc_labs, k = 5)
df_clusters <- data.frame(id = names(groupes_numeros), cluster = as.factor(groupes_numeros)) %>%
  left_join(table_noeuds_update %>% select(id, label, pole_de_recherche), by = "id")

write.csv2(df_clusters, "Composition_Clusters_Labos.csv", row.names = FALSE)

# --- CODE POUR AFFICHER LE DENDROGRAMME À L'ÉCRAN ---

#  OUVRIR UNE FENÊTRE GRAPHIQUE (Au lieu de png())
# Option A : Dans RStudio, cliquez sur "Zoom" dans l'onglet Plots après l'exécution
# Option B : Forcer une grande fenêtre
windows(width = 14, height = 8) # Ou quartz() sur Mac, x11() sur Linux

#  DESSINER LE GRAPHIQUE
layout(matrix(c(1, 2), nrow = 1), widths = c(0.85, 0.15)) # Un peu plus de place pour le graphe

# Zone du dendrogramme
par(mar = c(6, 4, 4, 2)) # Marges réduites
plot(dendro_colored, 
     main = "Classification hiérarchique (UR001-UR149)", 
     ylab = "Distance (Ward.D2)", 
     leaflab = "perpendicular",
     cex.main = 1.2)

# Ajouter les rectangles des clusters (k=5)
rect.hclust(hc_labs, k = 5, border = "red", lwd = 2)

# Zone de la légende
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", 
       legend = names(pole_colors_dendro), 
       col = pole_colors_dendro, 
       pch = 19, 
       title = "Pôles de recherche", 
       bty = "n",
       cex = 0.9)

# Reset du layout
layout(1)

# Graphique 2D avec MDS (Multi-Dimensional Scaling)

# Réduction dimensionnelle 2D (cmdscale)
coords <- cmdscale(mat_dist, k = 2)
coords_df <- data.frame(
  x = coords[,1],
  y = coords[,2],
  id = rownames(coords)
)

# Ajouter le label et le pôle de recherche aux coordonnées
coords_df <- coords_df %>%
  left_join(table_noeuds_update %>% select(id, label, pole_de_recherche), by = "id")

# Optionnel : Couper le dendrogramme pour obtenir des clusters et les ajouter aux coordonnées
# Définir le nombre de groupes (à ajuster visuellement sur le dendrogramme)
nb_groupes <- 5 # Exemple, ajustez cette valeur
coords_df$cluster <- as.factor(cutree(hc_labs, k = nb_groupes)[coords_df$id])

# Visualisation des clusters en 2D
ggplot(coords_df, aes(x = x, y = y, color = cluster, shape = pole_de_recherche)) +
  geom_point(size = 4) +
  geom_text(aes(label = label), size = 3, vjust = 1.5, check_overlap = TRUE) + # Ajout de check_overlap
  labs(title = "Représentation 2D des laboratoires par MDS et Clusters",
       subtitle = paste0("Nombre de clusters : ", nb_groupes)) +
  theme_minimal() +
  theme(legend.position = "bottom")

#####   17 - Infographie synthétique générale   #####

# Préparation g1_data (CORRECTION : variable manquante)
g1_data <- table_liens_update %>%
  select(labo_id = source, label_liens) %>%
  bind_rows(table_liens_update %>% select(labo_id = target, label_liens)) %>%
  distinct(labo_id, label_liens) %>%
  count(label_liens, name = "n")

g1_data <- g1_data %>% mutate(color_key = paste0("participation_", label_liens))

g1_infog <- ggplot(g1_data, aes(x = reorder(label_liens, n), y = n, fill = color_key)) +
  geom_col() + coord_flip() + scale_fill_manual(values = participation_colors) +
  theme_minimal() + labs(title = "Volume : Labos par dispositif", x = NULL, y = "Nombre de labos") +
  theme(legend.position = "none")

# g2 : Histogramme de participation
participation_data <- table_liens_update %>%
  select(labo_id = source, label_liens) %>%
  bind_rows(table_liens_update %>% select(labo_id = target, label_liens)) %>%
  distinct(labo_id, label_liens) %>%
  group_by(labo_id) %>% summarise(nb_projets = n()) %>%
  right_join(table_noeuds_update %>% select(id), by = c("labo_id" = "id")) %>%
  mutate(nb_projets = replace_na(nb_projets, 0)) %>%
  mutate(cat_projets = ifelse(nb_projets >= 3, "3+", as.character(nb_projets)))

g2_infog <- ggplot(participation_data, aes(x = cat_projets)) +
  geom_bar(fill = "#4DAF4A") + theme_minimal() +
  labs(title = "Engagement : Nb de projets par labo", x = "Nombre de types de projets", y = "Nb de laboratoires")

# g3 : Top 10 EI Index
g3_infog <- table_noeuds_update %>%
  filter(degre_simple >= 5) %>% slice_max(EI, n = 10) %>%
  ggplot(aes(x = reorder(label, EI), y = EI, fill = pole_de_recherche)) +
  geom_col() + coord_flip() + scale_fill_manual(values = pole_colors) +
  labs(title = "Top 10 : Ouverture (EI Index)", subtitle = "Seuil min. 5 collaborations",
       x = NULL, y = "EI Index (proche de 1 = très ouvert)") +
  theme_minimal() + theme(legend.position = "bottom")

# g4 : Heatmap des interactions entre Pôles
inter_pole_matrix <- table_liens_update %>%
  count(pole_source, pole_target) %>%
  filter(!is.na(pole_source), !is.na(pole_target))

g4_infog <- ggplot(inter_pole_matrix, aes(x = pole_source, y = pole_target, fill = n)) +
  geom_tile() + scale_fill_gradient(low = "white", high = "#E41A1C") +
  geom_text(aes(label = n), size = 3) + theme_minimal() +
  labs(title = "Interactions entre Pôles", x = "Pôle Source", y = "Pôle Cible", fill = "Nb Liens") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Assemblage
library(patchwork)
infographie_generale <- (g1_infog | g2_infog) / (g3_infog | g4_infog) +
  plot_annotation(title = 'Synthèse Globale de la Collaboration Inter-Laboratoires',
                  subtitle = 'Analyse des dispositifs, de l\'engagement et de l\'ouverture interdisciplinaire',
                  theme = theme(plot.title = element_text(size = 18, face = "bold")))

print(infographie_generale)
ggsave("Infographie_Generale_Synthese.png", infographie_generale, width = 14, height = 12, dpi = 300)

#####   18 - Infographie synthétique Top 10   #####

# Fonction utilitaire pour générer les Top 10 barplots
creer_top10_plot <- function(df, metrique, titre, label_x, palette) {
  df %>%
    filter(id >= "UR001" & id <= "UR350") %>%
    slice_max(get(metrique), n = 10, with_ties = FALSE) %>%
    ggplot(aes(x = reorder(label, get(metrique)), y = get(metrique), fill = pole_de_recherche)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = palette) +
    theme_minimal() +
    labs(title = titre, x = NULL, y = label_x) +
    theme(legend.position = "none",
          plot.title = element_text(size = 11, face = "bold"))
}

# Génération des graphiques
g1_top <- creer_top10_plot(table_noeuds_update, "degre_simple",
                           "Top 10 : Participations", "Volume total de projets", pole_colors)
g2_top <- creer_top10_plot(table_noeuds_update, "degre_agreges",
                           "Top 10 : Collaborations", "Nombre de partenaires", pole_colors)
g3_top <- creer_top10_plot(table_noeuds_update, "betweenness",
                           "Top 10 : Intermédiarité", "Score de passage (Ponts)", pole_colors)
g4_top <- creer_top10_plot(table_noeuds_update, "closeness",
                           "Top 10 : Proximité", "Accessibilité au réseau", pole_colors)

# Fusion des graphes dans une fiche synthétique
planche_centralites <- ((g1_top | g2_top) / (g3_top | g4_top)) +
  plot_layout(guides = 'collect') +
  plot_annotation(
    title = 'Analyse Comparative des principaux laboratoires (UR001 - UR350)',
    subtitle = 'Recherche des laboratoires remarquables',
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5)
    )
  ) &
  theme(legend.position = "bottom")


print(planche_centralites)
ggsave("Planche_Top10_Centralites_Filtre.png", planche_centralites, width = 14, height = 12, dpi = 300)
#####   19 - Infographie par laboratoires   ######

MOYENNE_EI_REF <- mean(EI$EI, na.rm = TRUE)

generer_fiche_labo <- function(id_labo) {
  infos_labo <- table_noeuds_update %>% filter(id == id_labo)
  if(nrow(infos_labo) == 0) return("ID non trouvé")
  
  stats_df <- data.frame(
    Metrique = c("Participations aux projets","Nombre de collaborations", "Projets MSHS-T",
                 "Projets TIRIS", "Projets Défis-clés", "EI Index", "Moyenne EI"),
    Valeur = c(infos_labo$degre_simple, infos_labo$degre_agrege,
               infos_labo$participation_Projet_MSHS_T, infos_labo$participation_Projet_TIRIS,
               infos_labo$participation_Projet_Defis_Cles, round(infos_labo$EI, 3), round(MOYENNE_EI_REF, 3))
  )
  
  g_stats <- ggplot(stats_df, aes(x = reorder(Metrique, Valeur), y = Valeur, fill = Metrique)) +
    geom_col(show.legend = FALSE) + geom_text(aes(label = Valeur), hjust = -0.2, fontface = "bold", size = 4) +
    coord_flip() + scale_fill_manual(values = stats_colors) + scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    theme_minimal() + labs(title = "Indicateurs statistiques", x = NULL, y = NULL)
  
  library(stringr)
  top_p <- table_liens_update %>%
    filter(source == id_labo | target == id_labo) %>%
    mutate(part_id = ifelse(source == id_labo, target, source)) %>%
    filter(str_detect(part_id, "^UR")) %>%
    left_join(table_noeuds_update %>% select(id, label, pole_de_recherche), by = c("part_id" = "id")) %>%
    group_by(label, pole_de_recherche) %>% summarise(poids = sum(weight), .groups = "drop") %>%
    slice_max(poids, n = 15, with_ties = FALSE)
  
  g_part <- ggplot(top_p, aes(x = reorder(label, poids), y = poids, fill = pole_de_recherche)) +
    geom_col() + coord_flip() + scale_fill_manual(values = pole_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + theme_minimal() +
    labs(title = "Principaux partenaires", x = NULL, y = "Nombre de collaborations") +
    theme(legend.position = "bottom", legend.text = element_text(size = 7))
  
  g_typo <- table_liens_update %>%
    filter(source == id_labo | target == id_labo) %>%
    count(type_relation_clean) %>%
    mutate(type_relation_clean = factor(type_relation_clean, levels = niveaux_ordres)) %>%
    ggplot(aes(x = type_relation_clean, y = n, fill = type_relation_clean)) +
    geom_bar(stat = "identity", show.legend = FALSE) + geom_text(aes(label = n), vjust = -0.5, fontface = "bold") +
    scale_fill_manual(values = type_colors) + scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    theme_minimal() + labs(title = "Type de liens", x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8))
  
  fiche <- (g_part | (g_stats / g_typo)) + plot_layout(widths = c(1.3, 1)) +
    plot_annotation(title = paste("Laboratoire :", infos_labo$label),
                    theme = theme(plot.title = element_text(size = 20, face = "bold", color = "#2c3e50", margin = margin(b = 10)),
                                  plot.margin = margin(10, 10, 20, 10)))
  
  ggsave(paste0("Fiche_UR_", id_labo, ".png"), fiche, width = 14, height = 10, dpi = 300)
  return(fiche)
}

generer_fiche_labo("UR024")

#####   20 - EXPORT FINAL DES TABLES CONSOLIDÉES   #####

write.csv(table_noeuds_update, "table_noeuds_update_FINAL.csv", row.names = FALSE)
write.csv(table_liens_update, "table_liens_update_FINAL.csv", row.names = FALSE)

cat("\n=== SCRIPT TERMINÉ AVEC SUCCÈS ===\n")
cat("Tables finales exportées : table_noeuds_update_FINAL.csv et table_liens_update_FINAL.csv\n")
