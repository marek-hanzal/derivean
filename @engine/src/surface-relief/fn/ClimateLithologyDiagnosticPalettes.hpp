#pragma once

#include <array>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Meteorological precipitation palette [mm/yr]: arid charcoal-umber at 0 -> dry mist -> temperate cerulean ->
// deep monsoon cobalt -> high-rainfall violet-indigo.
inline constexpr std::array<glm::vec3, 5U> precipitationPaletteStops{{
    {0.10f, 0.09f, 0.10f},
    {0.26f, 0.50f, 0.68f},
    {0.14f, 0.66f, 0.78f},
    {0.18f, 0.40f, 0.84f},
    {0.46f, 0.24f, 0.88f},
}};

// Budyko aridity index palette (E_p / P): humid emerald-teal -> sub-humid sage -> semi-arid ochre ->
// arid terracotta -> hyper-arid bright desert sand.
inline constexpr std::array<glm::vec3, 5U> aridityPaletteStops{{
    {0.08f, 0.42f, 0.46f},
    {0.26f, 0.60f, 0.40f},
    {0.76f, 0.68f, 0.30f},
    {0.84f, 0.42f, 0.18f},
    {0.96f, 0.84f, 0.64f},
}};

// Sedimentary cover thickness palette (siliciclastic + carbonate [m]): bare bedrock slate -> thin silt umber ->
// warm sandstone ochre -> thick carbonate buff -> bright chalk ivory.
inline constexpr std::array<glm::vec3, 5U> sedimentCoverPaletteStops{{
    {0.07f, 0.08f, 0.10f},
    {0.34f, 0.27f, 0.20f},
    {0.64f, 0.48f, 0.28f},
    {0.84f, 0.72f, 0.48f},
    {0.96f, 0.93f, 0.82f},
}};

// Volcanic edifice thickness palette (mafic + felsic [m]): zero dark basalt slate -> deep volcanic crimson ->
// lava vermilion -> bright volcanic amber -> incandescent gold peaks.
inline constexpr std::array<glm::vec3, 5U> volcanicEdificesPaletteStops{{
    {0.06f, 0.07f, 0.10f},
    {0.44f, 0.12f, 0.16f},
    {0.80f, 0.24f, 0.14f},
    {0.96f, 0.56f, 0.18f},
    {1.00f, 0.92f, 0.62f},
}};

// Paleo-glacial erosion depth palette [m]: zero neutral charcoal -> alpine slate-blue -> glacial teal ->
// bright ice cyan -> polar frost white.
inline constexpr std::array<glm::vec3, 5U> glacialErosionPaletteStops{{
    {0.07f, 0.08f, 0.11f},
    {0.18f, 0.30f, 0.48f},
    {0.22f, 0.56f, 0.72f},
    {0.58f, 0.82f, 0.92f},
    {0.94f, 0.98f, 1.00f},
}};

// Pedogenic soil thickness palette [m]: zero bare bedrock slate -> thin silt tan -> warm brown loam ->
// rich humus umber -> deep fertile chernozem amber-gold.
inline constexpr std::array<glm::vec3, 5U> soilThicknessPaletteStops{{
    {0.08f, 0.08f, 0.10f},
    {0.40f, 0.31f, 0.22f},
    {0.62f, 0.43f, 0.24f},
    {0.80f, 0.61f, 0.32f},
    {0.95f, 0.84f, 0.54f},
}};

// Terrestrial vegetation carbon density palette [kg C/m^2]: zero barren slate -> olive lichen ->
// sunlit meadow chartreuse -> rich temperate green -> deep rainforest emerald.
inline constexpr std::array<glm::vec3, 5U> vegetationBiomassPaletteStops{{
    {0.07f, 0.08f, 0.10f},
    {0.34f, 0.42f, 0.22f},
    {0.46f, 0.66f, 0.24f},
    {0.18f, 0.56f, 0.26f},
    {0.07f, 0.36f, 0.22f},
}};

// Biogenic reef, pelagic ooze, and uplifted fossil carbonate thickness palette [m]: zero neutral slate ->
// deep lagoon teal -> luminous coral turquoise -> warm reef sand -> bright aragonite/chalk ivory.
inline constexpr std::array<glm::vec3, 5U> biogenicCarbonatePaletteStops{{
    {0.07f, 0.08f, 0.10f},
    {0.12f, 0.42f, 0.48f},
    {0.20f, 0.72f, 0.72f},
    {0.78f, 0.84f, 0.68f},
    {0.97f, 0.95f, 0.86f},
}};

} // namespace derivean::engine::surfaceExplorer::detail
