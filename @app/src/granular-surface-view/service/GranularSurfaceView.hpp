#pragma once

#include "granular-surface-lab/schema/AxialCell.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Geometry.h>
#include <span>
#include <vector>

namespace derivean::application::ui {

class GranularSurfaceView final : public Rml::Element {
public:
    explicit GranularSurfaceView(const Rml::String& tag);

    void setProfile(std::span<const simulation::granularSurfaceLab::AxialCell> cells,
        std::span<const double> bedElevationsMeters, std::span<const double> heightsMeters,
        double spacingMeters, double referenceHeightMeters, double azimuthRadians);

protected:
    void OnRender() override;
    void OnResize() override;

private:
    std::vector<simulation::granularSurfaceLab::AxialCell> cells_;
    std::vector<double> bedElevationsMeters_;
    std::vector<double> heightsMeters_;
    double spacingMeters_ = 0.0;
    double referenceHeightMeters_ = 0.0;
    double azimuthRadians_ = 0.0;
    Rml::Geometry mesh_;
    bool needsMesh_ = true;
};

void registerGranularSurfaceView();

} // namespace derivean::application::ui
