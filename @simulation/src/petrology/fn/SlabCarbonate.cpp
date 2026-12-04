#include "petrology/fn/SlabCarbonate.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::petrology {
namespace {

constexpr double FirstPressurePa = 0.5e9, PressureStepPa = 0.5e9;
constexpr double FirstKelvin = 300.0 + 273.15, TemperatureStepK = 50.0;
constexpr double PpmToMolPerKgWater = 1.0e-6 / 0.012011; // IUPAC standard atomic weight of C
constexpr int PressureSamples = 10, TemperatureSamples = 11;

// Lan et al. (2023), doi:10.1016/j.epsl.2023.117989, Fig. 5D, credits/planet.md.
// Table EA2.xlsx, SHA-256 fe9c15036880c8f8989295f5c22160a11aa28be9b0676f3faf9a678e45b80c9e.
// Calcite/aragonite in water (elemental C ppm) on 0.5-5.0 GPa x 300-800 °C grid.
constexpr double CarbonPpm[PressureSamples][TemperatureSamples] = {
    {43.8184, 32.49457, 33.19074, 43.2, 60.0, 82.8, 109.2, 139.2, 172.8, 207.6, 243.6},
    {73.61853, 61.2, 75.6, 100.8, 135.6, 183.6, 244.8, 321.6, 411.6, 518.4, 638.4},
    {128.09083, 128.4, 147.6, 181.2, 234.0, 310.8, 415.2, 553.2, 722.4, 933.6, 1182.0},
    {228.0, 243.6, 270.0, 310.8, 378.0, 477.6, 620.4, 810.0, 1050.0, 1359.6, 1730.4},
    {415.2, 427.2, 464.4, 518.4, 597.6, 717.6, 891.6, 1131.6, 1434.0, 1828.8, 2308.8},
    {742.8, 720.0, 760.8, 832.8, 927.6, 1064.4, 1266.0, 1546.8, 1909.2, 2374.8, 2968.8},
    {1363.2, 1197.6, 1207.2, 1288.8, 1408.8, 1564.8, 1786.8, 2107.2, 2516.4, 3055.2, 3691.2},
    {2620.8, 2025.6, 1896.0, 1950.0, 2085.6, 2262.0, 2500.8, 2838.0, 3286.8, 3871.2, 4606.8},
    {5186.4, 3514.8, 3000.0, 2922.0, 3027.6, 3222.0, 3464.4, 3818.4, 4282.8, 4896.0, 5692.8},
    {10179.6, 6207.6, 4802.4, 4372.8, 4351.2, 4509.6, 4783.2, 5116.8, 5580.0, 6208.8, 6981.6},
};

} // namespace

double slabCarbonateMolPerKgWater(double pressurePa, double kelvin) {
    if (!(pressurePa > 0.0 && kelvin > 0.0) || !std::isfinite(pressurePa) || !std::isfinite(kelvin)) return 0.0;
    const double p = std::clamp((pressurePa - FirstPressurePa) / PressureStepPa, 0.0, double(PressureSamples - 1));
    const double t = std::clamp((kelvin - FirstKelvin) / TemperatureStepK, 0.0, double(TemperatureSamples - 1));
    const int row = std::min(int(p), PressureSamples - 2), column = std::min(int(t), TemperatureSamples - 2);
    const double lowerPressure = std::lerp(CarbonPpm[row][column], CarbonPpm[row][column + 1], t - column);
    const double higherPressure = std::lerp(CarbonPpm[row + 1][column], CarbonPpm[row + 1][column + 1], t - column);
    return std::lerp(lowerPressure, higherPressure, p - row) * PpmToMolPerKgWater;
}

} // namespace derivean::petrology
