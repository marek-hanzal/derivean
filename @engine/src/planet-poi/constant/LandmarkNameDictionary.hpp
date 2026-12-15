#pragma once

#include <array>
#include <string_view>

namespace derivean::engine::planetPointOfInterest {

// 160 distinct Latin-, Nordic-, and classical-atlas-inspired geographical root names for deterministic planetary
// toponymy. Zero duplicates; paired with physically appropriate geological generic terms per landmark category.
inline constexpr std::array<std::string_view, 160> landmarkRootNames{{
    "Valdris",  "Solvane",  "Kestrel", "Morven",   "Pyros",    "Alcor",  "Breva",   "Calder",  "Drava",   "Elara",
    "Fenris",   "Galba",    "Halcyon", "Ignis",    "Jovian",   "Korin",  "Lyra",    "Maris",   "Nerva",   "Orin",
    "Pelor",    "Quor",     "Riven",   "Soren",    "Talis",    "Umbra",  "Vesper",  "Xanthe",  "Ymir",    "Zephyr",
    "Aethel",   "Boreas",   "Caelum",  "Dorian",   "Eridan",   "Falkan", "Garrick", "Helios",  "Ilion",   "Jorvik",
    "Kaldor",   "Lorent",   "Maren",   "Norden",   "Oakhaven", "Pallas", "Quirina", "Rhaetia", "Sabina",  "Tauris",
    "Ulster",   "Varna",    "Warden",  "Xeros",    "Yarrow",   "Zoran",  "Alba",    "Branor",  "Cinder",  "Delos",
    "Ephyra",   "Faro",     "Graven",  "Hesper",   "Iberis",   "Janus",  "Karson",  "Lavinia", "Meldor",  "Naxos",
    "Ostrava",  "Paros",    "Quenby",  "Rostov",   "Selene",   "Thule",  "Ursa",    "Vaelor",  "Wester",  "Xylos",
    "Ydalir",   "Zelva",    "Arden",   "Belis",    "Corvus",   "Dalar",  "Eskil",   "Freyr",   "Gondar",  "Harald",
    "Idris",    "Jutland",  "Karst",   "Linden",   "Mora",     "Narvik", "Oland",   "Parnass", "Quintus", "Rovik",
    "Skagen",   "Troms",    "Upland",  "Vester",   "Weyr",     "Xander", "Ystad",   "Zinder",  "Aurelia", "Balkan",
    "Carpath",  "Dolomite", "Etruria", "Fjordor",  "Gotland",  "Hebrid", "Illyria", "Jura",    "Karelia", "Ligur",
    "Massilia", "Noricum",  "Olympos", "Pannonia", "Quercy",   "Rhone",  "Sarmat",  "Thessal", "Umbria",  "Valois",
    "Weser",    "Xanthos",  "Yukon",   "Zama",     "Avernus",  "Beryll", "Calyx",   "Dione",   "Erebus",  "Fulgor",
    "Glacis",   "Hyperion", "Iapetus", "Jotun",    "Kronos",   "Ladon",  "Mimas",   "Notus",   "Ophir",   "Phoebe",
    "Quasar",   "Rhea",     "Stygian", "Tethys",   "Urania",   "Vesta",  "Wotan",   "Xenon",   "Yggdril", "Zeno",
}};

inline constexpr std::array<std::string_view, 6> peakGenericSuffixes{{
    "Massif",
    "Range",
    "Peaks",
    "Cordillera",
    "Ridge",
    "Highlands",
}};

inline constexpr std::array<std::string_view, 6> basinGenericSuffixes{{
    "Basin",
    "Trench",
    "Depression",
    "Rift",
    "Trough",
    "Chasm",
}};

inline constexpr std::array<std::string_view, 3> riftGenericSuffixes{{
    "Rift",
    "Trough",
    "Chasm",
}};

inline constexpr std::array<std::string_view, 4> eruptingVolcanoSuffixes{{
    "Caldera",
    "Mons",
    "Vents",
    "Volcano",
}};

inline constexpr std::array<std::string_view, 3> magmaHotspotSuffixes{{
    "Magma Sea",
    "Cauldron",
    "Caldera",
}};

inline constexpr std::array<std::string_view, 4> faultGenericSuffixes{{
    "Escarpment",
    "Fault",
    "Suture",
    "Scarp",
}};

inline constexpr std::array<std::string_view, 4> anomalyGenericSuffixes{{
    "Shield",
    "Craton",
    "High",
    "Pole",
}};

} // namespace derivean::engine::planetPointOfInterest
