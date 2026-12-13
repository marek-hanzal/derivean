#pragma once
#include "world-fracture/schema/ContactMotion.hpp"
#include "world-fracture/schema/FaultClearance.hpp"
#include "world-fracture/schema/FaultGeometry.hpp"
#include "world-fracture/schema/FaultSection.hpp"
#include "world-layout/schema/MaterialContact.hpp"
#include <optional>
#include <span>

namespace derivean::world {

[[nodiscard]] bool validFaultSection(const FaultSection& section);

// As in Transform.hpp, change basis using a rigid material frame. Preserve all five signed or unsigned lengths.
[[nodiscard]] FaultSection localFaultSection(const MaterialFrame& frame, FaultSection section);
[[nodiscard]] FaultSection planetFaultSection(const MaterialFrame& frame, FaultSection section);

// All corners and the query point share the coordinates of section.frame.originMeters.
// An invalid section or point yields no reading. The rim and the faces are outside the open interior.
[[nodiscard]] std::optional<FaultGeometry> faultGeometry(const FaultSection& section);
[[nodiscard]] std::optional<FaultClearance> faultClearance(const FaultSection& section, Vector3Double pointMeters);

// Index by MaterialContact::first and ::second in the sample's share order.
// Supply accepted displacements at the interface in the same axes as the area vector.
[[nodiscard]] std::optional<ContactMotion> resolveContactMotion(const MaterialContact& contact,
                                                                std::span<const Vector3Double> displacementsMeters);

} // namespace derivean::world
