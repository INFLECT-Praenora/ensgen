// BIOMD0000000427 (Bianconi 2012): species, initial values, rate laws and parameter values, generated from
// the model's Antimony form (BioModels SBML converted with Tellurium; one compartment, cell_nsclc, volume 1).
// Used by the M1 rate-evaluation benchmark.

static const char* const kBianconiSpecies[] = {
    "EGFR_active",
    "D_SOS",
    "A_SOS",
    "Raf",
    "Ras_active",
    "Mek_active",
    "ERK",
    "ERK_active",
    "IGFR_active",
    "PI3KCA",
    "PI3KCA_active",
    "AKT_active",
    "AKT",
    "PP2A",
    "Ras",
    "Raf_active",
    "Mek",
    "RasGapActive",
    "RafPP",
    "P90RskInactive",
    "P90Rsk_Active",
};
static const double kBianconiInitial[] = {
    8000.0,  // EGFR_active
    120000.0,  // D_SOS
    0.0,  // A_SOS
    120000.0,  // Raf
    0.0,  // Ras_active
    0.0,  // Mek_active
    600000.0,  // ERK
    0.0,  // ERK_active
    800.0,  // IGFR_active
    120000.0,  // PI3KCA
    0.0,  // PI3KCA_active
    0.0,  // AKT_active
    600000.0,  // AKT
    120000.0,  // PP2A
    120000.0,  // Ras
    0.0,  // Raf_active
    600000.0,  // Mek
    120000.0,  // RasGapActive
    120000.0,  // RafPP
    120000.0,  // P90RskInactive
    0.0,  // P90Rsk_Active
};
struct BianconiReaction { const char* id; const char* consumed; const char* produced; const char* rate; };
static const BianconiReaction kBianconiReactions[] = {
    {"SOS_conformational_activation", "D_SOS EGFR_active", "A_SOS EGFR_active",
     "SOS_conformational_activation_k_SOS_E*EGFR_active*D_SOS^SOS_conformational_activation_n_SOS/(SOS_conformational_activation_KM_SOS_E^SOS_conformational_activation_n_SOS + D_SOS^SOS_conformational_activation_n_SOS)"},
    {"kRas_Activation", "A_SOS Ras", "Ras_active A_SOS",
     "A_SOS*kRas_Activation_k_Ras_SOS*Ras^kRas_Activation_n_Ras_SOS/(kRas_Activation_KM_Ras_SOS^kRas_Activation_n_Ras_SOS + Ras^kRas_Activation_n_Ras_SOS)"},
    {"EGFR_degradation", "EGFR_active", "",
     "gamma_EGFR*EGFR_active"},
    {"ERK_activationBy_Mek", "ERK Mek_active", "ERK_active Mek_active",
     "Mek_active*ERK_activationBy_Mek_k_ERK_MekActive*ERK/(ERK_activationBy_Mek_KM_ERK_MekActive + ERK)"},
    {"SOS_deactivationBy_P90", "P90Rsk_Active A_SOS", "D_SOS P90Rsk_Active",
     "P90Rsk_Active*SOS_deactivationBy_P90_k_D_SOS_P90Rsk*A_SOS^SOS_deactivationBy_P90_n_D_SOS/(SOS_deactivationBy_P90_KM_D_SOS_P90Rsk^SOS_deactivationBy_P90_n_D_SOS + A_SOS^SOS_deactivationBy_P90_n_D_SOS)"},
    {"SOS_activationBy_IGF", "IGFR_active D_SOS", "A_SOS IGFR_active",
     "IGFR_active*SOS_activationBy_IGF_k_A_SOS_I*D_SOS^SOS_activationBy_IGF_n_A_SOS_I/(SOS_activationBy_IGF_KM_A_SOS_I^SOS_activationBy_IGF_n_A_SOS_I + D_SOS^SOS_activationBy_IGF_n_A_SOS_I)"},
    {"PI3KCA_activationBy_IGF1R", "PI3KCA IGFR_active", "PI3KCA_active IGFR_active",
     "IGFR_active*PI3KCA_activationBy_IGF1R_k_PI3K_IGF1R*PI3KCA^PI3KCA_activationBy_IGF1R_n_PI3K_I/(PI3KCA_activationBy_IGF1R_KM_PI3K_IGF1R^PI3KCA_activationBy_IGF1R_n_PI3K_I + PI3KCA^PI3KCA_activationBy_IGF1R_n_PI3K_I)"},
    {"PI3KCA_activationBy_EGF", "PI3KCA EGFR_active", "PI3KCA_active EGFR_active",
     "EGFR_active*PI3KCA_activationBy_EGF_k_PI3K_EGF1R*EGFR_active*PI3KCA^PI3KCA_activationBy_EGF_n_PI3K_E/(PI3KCA_activationBy_EGF_KM_PI3K_EGF1R^PI3KCA_activationBy_EGF_n_PI3K_E + PI3KCA^PI3KCA_activationBy_EGF_n_PI3K_E)"},
    {"Akt_activationBy_PI3KCA", "AKT PI3KCA_active", "AKT_active PI3KCA_active",
     "PI3KCA_active*Akt_activationBy_PI3KCA_k_AKT_PI3K*AKT^Akt_activationBy_PI3KCA_n_AKT_PI3K/(Akt_activationBy_PI3KCA_KM_AKT_PI3K^Akt_activationBy_PI3KCA_n_AKT_PI3K + AKT^Akt_activationBy_PI3KCA_n_AKT_PI3K)"},
    {"Akt_deactivation", "AKT_active", "AKT",
     "Akt_deactivation_kd_AKT*AKT_active"},
    {"ERK_deactivationBy_PP2A", "ERK_active PP2A", "ERK PP2A",
     "PP2A*ERK_deactivationBy_PP2A_k_ERKactive_PP2A*ERK_active^ERK_deactivationBy_PP2A_n_ERKactive_PP2A/(ERK_deactivationBy_PP2A_KM_ERKactive_PP2A^ERK_deactivationBy_PP2A_n_ERKactive_PP2A + ERK_active^ERK_deactivationBy_PP2A_n_ERKactive_PP2A)"},
    {"PI3KCA_activationBy_kRas", "PI3KCA Ras_active", "PI3KCA_active Ras_active",
     "Ras_active*PI3KCA_activationBy_kRas_k_PI3K_Ras*PI3KCA^PI3KCA_activationBy_kRas_n_PI3K_Ras/(PI3KCA_activationBy_kRas_KM_PI3K_Ras^PI3KCA_activationBy_kRas_n_PI3K_Ras + PI3KCA^PI3KCA_activationBy_kRas_n_PI3K_Ras)"},
    {"Raf_activationBy_kRas", "Ras_active Raf", "Raf_active Ras_active",
     "Ras_active*Raf_activationBy_kRas_k_Raf_RasActive*Raf^Raf_activationBy_kRas_n_Raf_RasActive/(Raf_activationBy_kRas_KM_Raf_RasActive + Raf^Raf_activationBy_kRas_n_Raf_RasActive)"},
    {"Mek_activationBy_Raf", "Raf_active Mek", "Mek_active Raf_active",
     "Raf_active*Mek_activationBy_Raf_k_Mek_PP2A*Mek^Mek_activationBy_Raf_n_Mek_PP2A/(Mek_activationBy_Raf_KM_MekPP2A^Mek_activationBy_Raf_n_Mek_PP2A + Mek^Mek_activationBy_Raf_n_Mek_PP2A)"},
    {"Raf_deactivationBy_Akt", "AKT_active Raf_active", "Raf AKT_active",
     "AKT_active*Raf_deactivationBy_Akt_k_Raf_AKT*Raf_active^Raf_deactivationBy_Akt_n_Raf_AKT/(Raf_deactivationBy_Akt_KM_Raf_AKT^Raf_deactivationBy_Akt_n_Raf_AKT + Raf_active^Raf_deactivationBy_Akt_n_Raf_AKT)"},
    {"Ras_deactivation", "RasGapActive Ras_active", "Ras RasGapActive",
     "RasGapActive*Ras_deactivation_k_RasActiveRasGap*Ras_active^Ras_deactivation_n_RasActiveRasGap/(Ras_deactivation_KM_RasActiveRasGap^Ras_deactivation_n_RasActiveRasGap + Ras_active^Ras_deactivation_n_RasActiveRasGap)"},
    {"Mek_deactivation", "PP2A Mek_active", "Mek PP2A",
     "PP2A*Mek_deactivation_k_MekActivePP2A*Mek_active^Mek_deactivation_n_MekActivePP2A/(Mek_deactivation_KM_MekActivePP2A^Mek_deactivation_n_MekActivePP2A + Mek_active^Mek_deactivation_n_MekActivePP2A)"},
    {"IGFR_active_degradation", "IGFR_active", "",
     "gamma_IGFR*IGFR_active"},
    {"PI3KCA_deactivation", "PI3KCA_active", "PI3KCA",
     "kd_PI3K_a*PI3KCA_active"},
    {"Raf_deactivation", "RafPP Raf_active", "Raf RafPP",
     "RafPP*Raf_deactivation_k_RasActive_RafPP*Raf_active^Raf_deactivation_n_RasActive_RafPP/(Raf_deactivation_KM_RasActive_RafPP^Raf_deactivation_n_RasActive_RafPP + Raf_active^Raf_deactivation_n_RasActive_RafPP)"},
    {"P90_activationBy_ERK", "P90RskInactive ERK_active", "P90Rsk_Active ERK_active",
     "ERK_active*k_P90Rsk_ERKActive*P90RskInactive/(KM_P90Rsk_ERKActive + P90RskInactive)"},
    {"P90_deactivation", "P90Rsk_Active", "P90RskInactive",
     "P90_deactivation_kd_P90Rsk*P90Rsk_Active"},
};
struct BianconiParam { const char* name; double value; };
static const BianconiParam kBianconiParams[] = {
    {"gamma_IGFR", 0.02},
    {"kd_PI3K_a", 0.005},
    {"k_P90Rsk_ERKActive", 0.0213697},
    {"KM_P90Rsk_ERKActive", 763523.0},
    {"gamma_EGFR", 0.02},
    {"SOS_conformational_activation_k_SOS_E", 694.731},
    {"SOS_conformational_activation_n_SOS", 1.0},
    {"SOS_conformational_activation_KM_SOS_E", 6086070.0},
    {"kRas_Activation_k_Ras_SOS", 32.344},
    {"kRas_Activation_n_Ras_SOS", 1.0},
    {"kRas_Activation_KM_Ras_SOS", 35954.3},
    {"ERK_activationBy_Mek_k_ERK_MekActive", 9.85367},
    {"ERK_activationBy_Mek_KM_ERK_MekActive", 1007340.0},
    {"SOS_deactivationBy_P90_k_D_SOS_P90Rsk", 161197.0},
    {"SOS_deactivationBy_P90_n_D_SOS", 1.0},
    {"SOS_deactivationBy_P90_KM_D_SOS_P90Rsk", 896896.0},
    {"SOS_activationBy_IGF_k_A_SOS_I", 500.0},
    {"SOS_activationBy_IGF_n_A_SOS_I", 1.0},
    {"SOS_activationBy_IGF_KM_A_SOS_I", 100000.0},
    {"PI3KCA_activationBy_IGF1R_k_PI3K_IGF1R", 10.6737},
    {"PI3KCA_activationBy_IGF1R_n_PI3K_I", 1.0},
    {"PI3KCA_activationBy_IGF1R_KM_PI3K_IGF1R", 184912.0},
    {"PI3KCA_activationBy_EGF_k_PI3K_EGF1R", 10.6737},
    {"PI3KCA_activationBy_EGF_n_PI3K_E", 1.0},
    {"PI3KCA_activationBy_EGF_KM_PI3K_EGF1R", 184912.0},
    {"Akt_activationBy_PI3KCA_k_AKT_PI3K", 0.0566279},
    {"Akt_activationBy_PI3KCA_n_AKT_PI3K", 1.0},
    {"Akt_activationBy_PI3KCA_KM_AKT_PI3K", 653951.0},
    {"Akt_deactivation_kd_AKT", 0.005},
    {"ERK_deactivationBy_PP2A_k_ERKactive_PP2A", 8.8912},
    {"ERK_deactivationBy_PP2A_n_ERKactive_PP2A", 1.0},
    {"ERK_deactivationBy_PP2A_KM_ERKactive_PP2A", 3496490.0},
    {"PI3KCA_activationBy_kRas_k_PI3K_Ras", 0.0771067},
    {"PI3KCA_activationBy_kRas_n_PI3K_Ras", 1.0},
    {"PI3KCA_activationBy_kRas_KM_PI3K_Ras", 272056.0},
    {"Raf_activationBy_kRas_k_Raf_RasActive", 0.884096},
    {"Raf_activationBy_kRas_n_Raf_RasActive", 1.0},
    {"Raf_activationBy_kRas_KM_Raf_RasActive", 62464.6},
    {"Mek_activationBy_Raf_k_Mek_PP2A", 185.759},
    {"Mek_activationBy_Raf_n_Mek_PP2A", 1.0},
    {"Mek_activationBy_Raf_KM_MekPP2A", 4768350.0},
    {"Raf_deactivationBy_Akt_k_Raf_AKT", 15.1212},
    {"Raf_deactivationBy_Akt_n_Raf_AKT", 1.0},
    {"Raf_deactivationBy_Akt_KM_Raf_AKT", 119355.0},
    {"Ras_deactivation_k_RasActiveRasGap", 1509.36},
    {"Ras_deactivation_n_RasActiveRasGap", 1.0},
    {"Ras_deactivation_KM_RasActiveRasGap", 1432410.0},
    {"Mek_deactivation_k_MekActivePP2A", 2.83243},
    {"Mek_deactivation_n_MekActivePP2A", 1.0},
    {"Mek_deactivation_KM_MekActivePP2A", 518753.0},
    {"Raf_deactivation_k_RasActive_RafPP", 0.126329},
    {"Raf_deactivation_n_RasActive_RafPP", 1.0},
    {"Raf_deactivation_KM_RasActive_RafPP", 1061.71},
    {"P90_deactivation_kd_P90Rsk", 0.005},
};
