#include "world-flux/fn/UniformTransport.hpp"

#include "world-balance/fn/PostChange.hpp"
#include "world-flux/fn/PreparedProportion.hpp"
#include "world-flux/schema/StockWithdrawal.hpp"

#include <limits>

namespace derivean::world {
namespace {

// Consistent transport (Bryan et al., section 4.4 after equation 60, docs/credits.md).
// Each donor is homogeneous. Differences of rounded cumulative shares telescope,
// leaving at most half a count of error per prefix and none on complete withdrawal.
bool withdraw(const MaterialBalance& source, flux::StockWithdrawal& withdrawal, MaterialBalance& transfer) {
    auto& [sent, divisor] = withdrawal;
    if (source.mass <= 0) {
        return false;
    }
    const auto available = source.mass - sent.mass;
    if (transfer.mass > available || transfer.mass < -available) {
        return false;
    }
    const bool reverse = transfer.mass < 0;
    if (!sent.mass) {
        divisor = flux::prepareProportion(source.mass);
    }
    transfer.mass = reverse ? -transfer.mass : transfer.mass;
    sent.mass += transfer.mass;
    const auto share = [&](QuantityCount quantity, QuantityCount& previous, QuantityCount& amount) {
        if (!quantity) {
            return true;
        }
        const auto cumulative = flux::proportion(quantity, sent.mass, divisor);
        const auto before = previous;
        previous = cumulative;
        // A prefix moves monotonically from zero to quantity. Its difference
        // fits, but reversing the most negative count would not fit a signed
        // record. Admission must be identical with or without recording.
        amount = cumulative - before;
        return !reverse || amount != std::numeric_limits<QuantityCount>::min();
    };
    if (!share(source.internalEnergy, sent.internalEnergy, transfer.internalEnergy)) {
        return false;
    }
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (!share(source.momentum[axis], sent.momentum[axis], transfer.momentum[axis])) {
            return false;
        }
    }
    return true;
}

} // namespace

bool transportUniformStocks(std::span<const StockEdge> edges, std::span<const QuantityCount> signedMassCounts,
                            std::span<const MaterialBalance> opening, std::vector<MaterialBalance>& result,
                            std::vector<MaterialBalance>* transferred) {
    if (edges.size() != signedMassCounts.size() || transferred == &result) {
        return false;
    }
    std::vector<flux::StockWithdrawal> outgoing(opening.size());
    std::vector<MaterialBalance> incoming(opening.size());
    std::vector<MaterialBalance> records(transferred ? edges.size() : 0);
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto [first, second] = edges[index];
        if (first >= second || second >= opening.size()) {
            return false;
        }
        const auto mass = signedMassCounts[index];
        if (!mass) {
            continue;
        }
        const bool reverse = mass < 0;
        const auto donor = reverse ? second : first;
        const auto receiver = reverse ? first : second;
        MaterialBalance transfer{mass};
        if (!withdraw(opening[donor], outgoing[donor], transfer) || !postChange(incoming[receiver], transfer)) {
            return false;
        }
        if (transferred) {
            // Each face is written once. withdraw checked every reversed channel.
            if (reverse) {
                transfer.mass = -transfer.mass;
                transfer.internalEnergy = -transfer.internalEnergy;
                for (auto& component : transfer.momentum) {
                    component = -component;
                }
            }
            records[index] = transfer;
        }
    }

    // Incoming stock never participates in a withdrawal, even for a closed loop.
    for (std::size_t index = 0; index < opening.size(); ++index) {
        auto retained = opening[index];
        if (retained.mass < 0 || (!retained.mass && retained != MaterialBalance{}) ||
            !postChange(retained, outgoing[index].sent, true) || !postChange(incoming[index], retained)) {
            return false;
        }
    }
    result.swap(incoming);
    if (transferred) {
        transferred->swap(records);
    }
    return true;
}

} // namespace derivean::world
