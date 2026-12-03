#pragma once

namespace derivean::radiation {

struct ShortwaveGasColumn {
    double waterKgM2{};
    double carbonDioxideKgM2{};
    double nitrogenKgM2{};
    double oxygenKgM2{};
    bool operator==(const ShortwaveGasColumn&) const = default;
};

// Clear-sky fractions of incident stellar power. The returned power includes
// repeated reflection by the atmosphere and a Lambertian surface.
struct ShortwaveOptics {
    double blackReflectance{};
    double blackGroundTransmission{1.0};
    double whiteSurfaceReturn{1.0};
    double bottomLoss{1.0};

    double reflected(double groundAlbedo) const;
    double groundAbsorbed(double groundAlbedo) const;
};

// Component masses are vertical kg/m² columns, independent of gas molar mass.
ShortwaveOptics shortwaveAtmosphere(ShortwaveGasColumn gas, double surfaceKelvin);

} // namespace derivean::radiation
