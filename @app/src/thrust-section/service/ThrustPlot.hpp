#pragma once

#include "thrust-profile/fn/ThrustProfiles.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/ElementInstancer.h>
#include <RmlUi/Core/Geometry.h>
#include <RmlUi/Core/MeshUtilities.h>
#include <RmlUi/Core/RenderManager.h>
#include <algorithm>
#include <vector>

namespace derivean::application::ui {

// Own the section in the document. Scrolling only changes the draw offset, and a
// viewport resize rebuilds the one RmlUi geometry without another simulation query.
class ThrustPlot final : public Rml::Element {
  public:
    using Element::Element;
    static constexpr float aspectRatio = 3.f;

    static Rml::ElementPtr create(Rml::Element& parent, const simulation::planet::ThrustProfile& profile,
                                  double depthMeters, bool detail) {
        static Rml::ElementInstancerGeneric<ThrustPlot> instancer;
        auto element = instancer.InstanceElement(&parent, "thrust-plot", {});
        element->SetInstancer(&instancer);
        auto& plot = static_cast<ThrustPlot&>(*element);
        plot.samples_.reserve(profile.stations.size());
        const double origin = detail ? profile.stations.front().topDepthMeters : -profile.hostHeightMeters;
        const auto project = [&](double depth) {
            return static_cast<float>(std::clamp((depth - origin) / depthMeters, 0., 1.));
        };
        for (const auto& station : profile.stations) {
            // Convert both edges from the reference sphere to the local surface
            // in double precision before projecting into the unit rectangle.
            plot.samples_.push_back({static_cast<float>(station.distanceMeters / profile.reachMeters),
                                     project(station.topDepthMeters), project(station.bottomDepthMeters)});
        }
        return element;
    }

    bool GetIntrinsicDimensions(Rml::Vector2f& dimensions, float& ratio) override {
        ratio = aspectRatio;
        dimensions = {aspectRatio, 1.f};
        return true;
    }

  private:
    std::vector<Rml::Vector3f> samples_;
    Rml::Vector2f size_{};
    Rml::Geometry geometry_;

    Rml::Mesh sectionMesh() const {
        Rml::Mesh mesh;
        constexpr unsigned guideCount = 7; // Six quarter-grid lines and the incoming edge.
        mesh.vertices.reserve(samples_.size() * 4 + guideCount * 4);
        mesh.indices.reserve((samples_.size() - 1) * 12 + guideCount * 6);
        const float stroke = std::max(1.f, size_.y / 96.f);
        // Each pair of stations bounds a trapezoid. A fine line marks the
        // upper contact even when the rock itself is thinner than a pixel.
        for (const auto& sample : samples_) {
            const float distance = size_.x * sample.x;
            const float top = size_.y * sample.y;
            const float bottom = size_.y * sample.z;
            const int index = static_cast<int>(mesh.vertices.size());
            mesh.vertices.push_back({{distance, top}, {249, 175, 85, 255}, {}});
            mesh.vertices.push_back({{distance, bottom}, {183, 83, 45, 255}, {}});
            mesh.vertices.push_back({{distance, std::max(0.f, top - stroke)}, {255, 227, 168, 255}, {}});
            mesh.vertices.push_back({{distance, std::min(size_.y, top + stroke)}, {255, 227, 168, 255}, {}});
            if (index > 0) {
                for (const int right : {index, index + 2}) {
                    mesh.indices.insert(mesh.indices.end(), {right - 4, right - 3, right, right, right - 3, right + 1});
                }
            }
        }
        const Rml::ColourbPremultiplied grid{25, 30, 35, 38};
        for (float quarter : {0.25f, 0.5f, 0.75f}) {
            Rml::MeshUtilities::GenerateQuad(mesh, {quarter * size_.x, 0.f}, {stroke, size_.y}, grid);
            Rml::MeshUtilities::GenerateQuad(mesh, {0.f, quarter * size_.y}, {size_.x, stroke}, grid);
        }
        const auto& entry = samples_.front();
        Rml::MeshUtilities::GenerateQuad(mesh, {0.f, size_.y * entry.y}, {3.f * stroke, size_.y * (entry.z - entry.y)},
                                         {255, 227, 168, 255});
        return mesh;
    }

    void OnRender() override {
        const auto size = GetBox().GetSize();
        if (size.x <= 0.f || size.y <= 0.f) {
            return;
        }
        if (!geometry_ || size != size_) {
            size_ = size;
            geometry_ = GetRenderManager()->MakeGeometry(sectionMesh());
        }
        geometry_.Render(GetAbsoluteOffset());
    }
};

} // namespace derivean::application::ui
