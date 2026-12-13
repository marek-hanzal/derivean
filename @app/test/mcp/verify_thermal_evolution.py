"""Separate fixed geometry, exact material stocks and the quantities derived from silicate energy."""

from verify_planet_material_mcp import (DEVIATION_FIELD, balance_counts, verify_volume_profiles,
                                        verify_voxel_material)


def verify_fixed_inventory(before, after):
    """Match all nonthermal fields across time, including the low bits lost in the kilogram projection."""
    depth = before["depthMeters"]
    verify_volume_profiles(after, depth)
    verify_voxel_material(after["voxel"])
    thermal_fields = {
        "temperatureKelvin", "meltMassFraction", DEVIATION_FIELD,
        "specificInternalEnergyJoulesPerKilogram", "ownerSpecificInternalEnergyJoulesPerKilogram",
        "centerSpecificInternalEnergyJoulesPerKilogram", "minimumSpecificInternalEnergyJoulesPerKilogram",
        "maximumSpecificInternalEnergyJoulesPerKilogram", "projectedInternalEnergyJoules",
    }

    def fixed(value):
        if isinstance(value, list):
            return [fixed(item) for item in value]
        if not isinstance(value, dict):
            return value
        if value.get("material") == "silicate" and "exactBalance" in value:
            mass, _, *momentum = balance_counts(value)
            return dict(value, exactBalance=(mass, *momentum), internalEnergyJoules=None)
        # Flow is an interval observation, absent before the first tick.
        return {key: None if key in thermal_fields else fixed(item)
                for key, item in value.items() if key != "mantleFlow"}

    assert fixed(before) == fixed(after), ("Material identity, mass, metal energy or geometry changed", depth)


def verify_surface_cooling(before, after):
    """A fixed near-surface silicate owner must lose energy from the hot initial state."""
    verify_fixed_inventory(before, after)
    initial, current = (volume["materialProfile"] for volume in (before, after))
    original, final = (balance_counts(profile["portions"][0])[1] for profile in (initial, current))
    assert final < original, (before["depthMeters"], original, final, "expected fewer energy counts")
    hot, cold = (profile["silicate"]["temperatureKelvin"] for profile in (initial, current))
    assert cold < hot, (before["depthMeters"], hot, cold, "expected cooling in K")
