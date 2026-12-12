"""Check historical reservoirs against the published planet without counting them twice."""

import math

from verify_planet_columns_mcp import require_match


def verify_pre_impact(state):
    history = state["preImpact"]
    bodies = history["target"], history["impactor"]
    assert state["magmaOcean"]["thermalBasis"] == "reference-adiabat"
    for body in bodies:
        silicates = body["silicateElementMassesKilograms"]
        metals = body["metalElementMassesKilograms"]
        assert all(value >= 0 for value in (*silicates.values(), *metals.values()))
        require_match("body mass", body["massKilograms"], math.fsum(silicates.values()) + math.fsum(metals.values()))
        assert 0 < body["coreRadiusMeters"] < body["radiusMeters"]
        assert body["coreBoundaryPressurePascals"] > 0 and body["mantleInternalEnergyJoules"] > 0
        assert body["coreInternalEnergyJoules"] is None
        require_match("self energy", body["selfGravitationalEnergyJoules"],
                      -0.6 * 6.67430e-11 * body["massKilograms"]**2 / body["radiusMeters"])
    for element, mass in state["magmaOcean"]["elementMassesKilograms"].items():
        require_match(element, mass + state["atmosphere"]["elementMassesKilograms"][element],
                      math.fsum(body["silicateElementMassesKilograms"][element] for body in bodies))
        require_match(element, state["liquidCore"]["elementMassesKilograms"][element],
                      math.fsum(body["metalElementMassesKilograms"][element] for body in bodies))
    target, impactor = (body["massKilograms"] for body in bodies)
    distance = math.fsum(body["radiusMeters"] for body in bodies)
    speed = history["relativeSpeedMetersPerSecond"]
    reduced = 1 / (1 / target + 1 / impactor)
    require_match("contact velocity", speed, math.sqrt(2 * 6.67430e-11 * (target + impactor) / distance))
    require_match("kinetic energy", history["kineticEnergyJoules"], reduced * speed**2 / 2)
    require_match("parabolic orbit", history["kineticEnergyJoules"], -history["mutualPotentialEnergyJoules"])
    require_match("mechanical balance", history["mechanicalEnergyJoules"],
                  math.fsum(body["selfGravitationalEnergyJoules"] for body in bodies))
    require_match("angular momentum", history["orbitalAngularMomentumKilogramMetersSquaredPerSecond"],
                  distance * math.sin(history["angleRadians"]) * speed * reduced)
