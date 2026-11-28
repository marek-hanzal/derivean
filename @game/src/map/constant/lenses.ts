import type { GlobeLensId } from "../type/GlobeView";

export interface GlobeLensSpec {
  id: GlobeLensId;
  key: string;
  label: string;
  hint: string;
  gradient: string;
  ticks: readonly [string, string, string];
}

// Seven analytical lenses for auditing planetary relief, sub-sea depressions, slopes, canyons/holes, climate, tectonics, and live weather.
export const GlobeLenses: readonly GlobeLensSpec[] = [
  {
    id: 0,
    key: "1",
    label: "Natural",
    hint: "Biomes, snowline & ocean bathymetry",
    gradient: "linear-gradient(90deg, #09204a 0%, #1b6a88 28%, #34622b 52%, #b5975c 76%, #e8eef5 100%)",
    ticks: ["Abyss", "Coast", "Alpine"],
  },
  {
    id: 1,
    key: "2",
    label: "Sub-Sea / Elev",
    hint: "Hypsometry: orange-red = DRY sub-0 basins/rifts · magenta = flooded shelf · green/gold = land",
    gradient: "linear-gradient(90deg, #4b1578 0%, #1b3688 18%, #24a8c4 36%, #df38a8 45%, #ff4d24 51%, #3d8c46 57%, #d89b38 78%, #f4f1ea 100%)",
    ticks: ["-6 km Sea", "Dry Sub-0", "+6 km Peak"],
  },
  {
    id: 2,
    key: "3",
    label: "Slope / Mtns",
    hint: "Steep mountain walls vs flat plains / tabletops",
    gradient: "linear-gradient(90deg, #1b2434 0%, #247872 30%, #e0a528 62%, #e83232 84%, #ff54c8 100%)",
    ticks: ["0° Flat", "18° Hill", "35°+ Cliff"],
  },
  {
    id: 3,
    key: "4",
    label: "Holes / Ridges",
    hint: "TPI over continents: orange-red = DRY sub-0 basin/rift · cyan/violet = canyon/hole · gold = ridge",
    gradient: "linear-gradient(90deg, #ff421f 0%, #9b2cff 18%, #18b8ff 36%, #3d4337 52%, #f09c24 76%, #fff2b0 100%)",
    ticks: ["Dry Sub-0", "Land / Coast", "+500 m Peak"],
  },
  {
    id: 4,
    key: "5",
    label: "Climate Zones",
    hint: "Köppen climate belts (Tropical, Desert, Steppe, Subtropical, Temperate, Taiga, Polar) + 0°C & ±23.5°/±66.5° lines",
    gradient: "linear-gradient(90deg, #0a6e38 0%, #3cb44b 15%, #e05a2b 32%, #e8b84b 46%, #c2d640 58%, #5ab854 70%, #1a8896 82%, #8a9ec4 91%, #dceeff 100%)",
    ticks: ["Tropical / Desert", "Temperate", "Taiga / Polar"],
  },
  {
    id: 5,
    key: "6",
    label: "Crust / Plates",
    hint: "Felsic crust thickness (0-64 km) + red/gold/cyan plate seams",
    gradient: "linear-gradient(90deg, #0d1c38 0%, #2298a8 26%, #3f7c58 46%, #e0962a 74%, #f23828 100%)",
    ticks: ["0 km Ocean", "18 km Craton", "60 km Orogen"],
  },
  {
    id: 6,
    key: "7",
    label: "Weather / Radar",
    hint: "Live Doppler rain/storm radar, lightning, dust storms, wind streams & active HURR / TORNADO / STORM pins",
    gradient: "linear-gradient(90deg, #1d5aa8 0%, #24d6ff 20%, #3de86b 38%, #ffc724 56%, #ff33ad 76%, #dc802e 100%)",
    ticks: ["Drizzle / Rain", "Thunderstorm", "Dust / Storm"],
  },
];
