"""Cross each polar axis at native resolution on the measured meridian of the paused planet."""

import math

from flight_window import capture, check_screen


def check_poles(game, state, render, ready):
    game.call("game_set_view", section=False)
    for sign, pole in ((1, "north"), (-1, "south")):
        screen = [0.5, 0.5]
        game.call("game_set_view", longitudeRadians=0, latitudeRadians=sign * math.pi / 2,
                  screen=screen, daylight=False)
        site = game.call("game_query", screen=screen)["reading"]
        center = site["centerOfMassMeters"]
        game.call("game_set_local_view", flight=True)
        initial = ready(game, state)
        radius = math.dist(initial["eyeMeters"], center)
        game.call("game_set_local_view", lookRadians=[0, -initial["pitchRadians"]])
        origins = set()
        # The 1.5 m entry offset at 60 degrees elevation starts 0.75 m short of the pole.
        # Move on the meridian at 1 m/s and measure actual S01 clearance at every stop.
        for index in range(3):
            if index:
                game.call("game_set_local_view", flySeconds=[0.75, 0, 0])
            view = ready(game, state)
            angle = (index - 1) * 0.75 / radius
            sine, cosine = math.sin(angle), math.cos(angle)
            eye = [center[0], center[1] + sign * radius * sine, center[2] + sign * radius * cosine]
            forward = [0, sign * cosine, -sign * sine]
            position_error = math.dist(eye, view["eyeMeters"])
            direction_error = math.dist(forward, view["forward"])
            assert view["right"] == [1, 0, 0] and view["speedMetersPerSecond"] == 1, view
            assert position_error < 1e-8 and direction_error < 1e-14, (position_error, direction_error, view)
            origins.add(tuple(view["originMeters"]))
            game.call("game_set_local_view", lookRadians=[0, -math.pi / 2])
            down = ready(game, state)
            assert down["eyeMeters"] == view["eyeMeters"], (view, down)
            probe, pixel = check_screen(game, down)
            assert probe["matter"]["status"] == probe["collision"]["status"] == "hit", probe
            assert pixel["matter"]["status"] == pixel["selection"]["status"] == "hit", pixel
            if index == 1:
                assert math.dist(probe["matter"]["positionMeters"], site["positionMeters"]) < 1e-8, probe
            if render:
                capture(game, f"{pole}-{index}", down)
            game.record(pole=pole, index=index, eyeMeters=view["eyeMeters"], originMeters=view["originMeters"],
                        positionErrorMeters=position_error, directionError=direction_error,
                        clearanceMeters=probe["matter"]["distanceMeters"] + down["nearMeters"],
                        pixel=pixel["screen"], selected=pixel["selection"])
            game.call("game_set_local_view", lookRadians=[0, math.pi / 2])
        assert len(origins) >= 2, (pole, origins)
        game.call("game_set_local_view", flight=False)
