#include "physics/service/JoltResources.hpp"

#include <algorithm>

namespace derivean {
namespace {

constexpr float JumpSpeed = 5.0f;         // m/s
constexpr float SwimStroke = 3.0f;        // m/s a jump gives while afloat
constexpr float WaterDamping = 3.0f;      // 1/s, vertical

} // namespace

Position JoltRuntime::eye() const {
    return asPosition(resources_->walker->GetPosition() + JPH::RVec3(0, PlayerEyeHeight, 0));
}

Position JoltRuntime::feet() const { return asPosition(resources_->walker->GetPosition()); }

Position JoltRuntime::velocity() const {
    const auto velocity = resources_->walker->GetLinearVelocity();
    return {velocity.GetX(), velocity.GetY(), velocity.GetZ()};
}

bool JoltRuntime::onGround() const {
    return resources_->walker->GetGroundState() == JPH::CharacterBase::EGroundState::OnGround;
}

void JoltRuntime::returnPlayer(Position feet) {
    resources_->walker->SetPosition(JPH::RVec3(feet[0], feet[1], feet[2]));
    resources_->walker->SetLinearVelocity(JPH::Vec3::sZero());
}

void JoltRuntime::movePlayer(float dt, const PlayerMove& move) {
    auto& simulation = *resources_;
    auto& walker = *simulation.walker;
    const auto gravity = simulation.system.GetGravity();
    const JPH::Vec3 asked(move.velocity[0], move.velocity[1], move.velocity[2]);
    const auto broadPhase = simulation.system.GetDefaultBroadPhaseLayerFilter(MovingLayer);
    const auto layers = simulation.system.GetDefaultLayerFilter(MovingLayer);
    const JPH::IgnoreSingleBodyFilter self(walker.GetInnerBodyID());

    if (move.mode == PlayerMove::Mode::Hold) {
        walker.SetLinearVelocity(JPH::Vec3::sZero());
    } else if (move.mode == PlayerMove::Mode::Fly) {
        walker.SetLinearVelocity(asked);
        walker.Update(dt, JPH::Vec3::sZero(), broadPhase, layers, self, {}, simulation.arena);
    } else {
        const auto previous = walker.GetLinearVelocity();
        const auto floor = walker.GetGroundVelocity();
        const auto posNow = walker.GetPosition();
        const bool onIce = move.iceFloorY > -1e8f
            && posNow.GetY() <= double(move.iceFloorY) + 0.015
            && posNow.GetY() >= double(move.iceFloorY) - 0.45
            && previous.GetY() <= 0.15f;
        const bool grounded = onIce
            || (walker.GetGroundState() == JPH::CharacterBase::EGroundState::OnGround
                && previous.GetY() <= floor.GetY() + 0.1f);
        JPH::Vec3 velocity = onIce ? JPH::Vec3::sZero() : (grounded ? floor : JPH::Vec3(0, previous.GetY(), 0));
        if (move.lift > 0) {
            velocity.SetY(velocity.GetY() * std::max(0.0f, 1 - WaterDamping * move.lift * dt));
            if (std::abs(asked.GetY()) > 0.01f) {
                const float blend = std::min(1.0f, 5.5f * dt);
                velocity.SetY(velocity.GetY() + (asked.GetY() - velocity.GetY()) * blend);
            }
            if (move.jump && move.lift >= 1 && asked.GetY() >= 0.0f) velocity.SetY(std::max(velocity.GetY(), SwimStroke));
        }
        if (grounded && move.jump) velocity += JPH::Vec3(0, JumpSpeed, 0);
        // Authoritative atmospheric wind, hurricane gale & tornado vortex forces (exempt in Fly/Hold!).
        const float airGain = grounded ? 0.65f : 1.15f;
        const JPH::Vec3 windPush(move.externalDrift[0] * airGain, 0.0f, move.externalDrift[2] * airGain);
        if (move.externalLift > 0.05f) {
            velocity.SetY(std::min(22.0f, velocity.GetY() + move.externalLift * dt));
        }
        const bool liftingOff = move.externalLift > 9.6f || velocity.GetY() > 0.4f;
        const float gravScale = (onIce && !liftingOff) ? 0.0f : (1.0f - move.lift);
        walker.SetLinearVelocity(velocity + JPH::Vec3(asked.GetX(), 0, asked.GetZ()) + windPush + gravity * (dt * gravScale));
        JPH::CharacterVirtual::ExtendedUpdateSettings settings;
        settings.mWalkStairsStepUp = JPH::Vec3(0, 0.27f, 0);
        settings.mStickToFloorStepDown = (liftingOff || onIce) ? JPH::Vec3::sZero() : JPH::Vec3(0, -0.28f, 0);
        walker.ExtendedUpdate(dt, (onIce && !liftingOff) ? JPH::Vec3::sZero() : gravity, settings, broadPhase, layers, self, {}, simulation.arena);
        if (move.iceFloorY > -1e8f && !liftingOff) {
            const auto afterPos = walker.GetPosition();
            // Catch any downward crossing from above the ice (including fast cliff/flight drops) without snapping up swimmers underneath.
            if (posNow.GetY() >= double(move.iceFloorY) - 0.55 && afterPos.GetY() < double(move.iceFloorY)) {
                walker.SetPosition(JPH::RVec3(afterPos.GetX(), double(move.iceFloorY), afterPos.GetZ()));
                auto afterVel = walker.GetLinearVelocity();
                if (afterVel.GetY() < 0.0f) {
                    afterVel.SetY(0.0f);
                    walker.SetLinearVelocity(afterVel);
                }
            }
        }
    }
    simulation.system.Update(dt, 1, &simulation.arena, &simulation.jobs);
}

} // namespace derivean
