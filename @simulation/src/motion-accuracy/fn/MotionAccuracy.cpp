#include "motion-accuracy/fn/MotionAccuracy.hpp"
#include "motion-accuracy-contact/fn/MixedContacts.hpp"
#include "motion-accuracy-edge/fn/ContactRefinements.hpp"
#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>

namespace derivean::simulation::motion {
refinement::RefinementRequestLaw motionAccuracy(std::size_t maximumResultPoints, std::stop_token cancellation) {
    return [maximumResultPoints, cancellation](const world::MatterView& matter,
                                               const graph::CalculationContext& context)
               -> std::expected<std::vector<refinement::RefinementCandidate>, std::string> {
        try {
            if (cancellation.stop_requested()) {
                return std::unexpected("motion refinement cancelled");
            }
            if (!matter || !matter->fields) {
                return std::unexpected("motion refinement requires a material view");
            }
            const auto capacity = std::min<std::size_t>(maximumResultPoints, std::numeric_limits<std::uint32_t>::max());
            if (matter->fields->extents.size() > capacity) {
                return std::unexpected("motion inventory exceeds the refinement point budget");
            }
            const auto contacts = accuracy::mixedContacts(matter, cancellation);
            if (!contacts) {
                return std::unexpected(contacts.error());
            }
            return accuracy::contactRefinements(matter, context, *contacts, capacity, cancellation);
        } catch (const std::bad_alloc&) {
            return std::unexpected("motion refinement exhausted storage");
        } catch (const std::length_error&) {
            return std::unexpected("motion refinement exceeded storage capacity");
        }
    };
}
} // namespace derivean::simulation::motion
