#pragma once

#include "weather/type/CloudGenus.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::weather {

// World-anchored cloud description for a renderer. Channel entry (x, z) of every band belongs to
// the column centred at ((x + ½), (z + ½)) · cell in world metres, and the whole field repeats
// after `span`. The renderer adds the detail below a cell; coverage, height, thickness, phase,
// shape and motion come from here.
struct CloudField {
    int size{};
    double cell{}, span{};   // m
    struct BandChannels {
        std::vector<float> cover;          // share of the sky
        std::vector<float> base, top;      // m above the sea
        std::vector<float> opticalDepth;
        std::vector<float> iceShare;       // of the condensed water
        std::vector<float> windX, windZ;   // m/s, direction of travel, to carry fine detail along
        std::vector<uint8_t> genus;        // Genus
    };
    std::array<BandChannels, AirBands> band;
    std::vector<float> heaping;      // 0 flat sheets to 1 towers
    std::vector<float> rain, snow;   // kg/m²/s at the ground
    // kg/m² of snow water equivalent (a millimetre of water each) lying on ground at SnowLadder[rung]
    // metres above `seaLevel`: entry [cell · SnowRungs + rung], with cell = z · size + x.
    std::vector<float> snowLadder;
    std::vector<float> snowLine;     // m above `seaLevel` per cell
    std::vector<float> aerosolDepth; // visible optical depth of fine ash and sulphate veil over the cell above the low band
    std::vector<float> hazeDepth;    // optical depth at 550 nm of the low band's haze and ash
    std::vector<float> hazeTop;      // m above `seaLevel` of the top of the low band
    // HazeColours entries per cell from cell · HazeColours: optical depth at red/blue relative to
    // 550 nm, then single-scattering albedo at red, green, and blue.
    std::vector<float> hazeColour;
    double hazeThickness{};          // m of the low band below hazeTop
    std::vector<float> ashAloft;     // kg/m² of fine ash in the air over the cell
    std::vector<float> ashLevel;     // m above `seaLevel` around which most of that ash floats
    double seaLevel{};               // m against the datum
};

} // namespace derivean::weather
