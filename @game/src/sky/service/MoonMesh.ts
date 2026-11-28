import {
  LessEqualDepth, Mesh, MeshBasicNodeMaterial, type Object3D, SphereGeometry, Vector3,
} from "three/webgpu";
import {
  Fn, cameraProjectionMatrix, cameraViewMatrix, clamp, dot, float, max, mix, normalLocal,
  normalize, positionLocal, pow, select, smoothstep, texture, uniform, uv, vec3, vec4,
} from "three/tsl";
import type { CelestialFrame } from "../../../contract/GameBridge";
import { horizonDip, sampleSkyLut, skyTransmittance } from "../fn/radiance";
import { getMoonTexture } from "../fn/skyAssets";
import { isMoonVisibleAboveHorizon } from "../fn/starColor";
import type { SkyNodes } from "../type/SkyNodes";

// Renders the Moon as a real 3D Sun-lit sphere (not a flat disc) textured with NASA LRO CGI Moon Kit albedo:
// - Tidally locked near-side prime meridian (`phiStart = -Math.PI / 2` aligns `u = 0.5` with `+Z` facing Earth)
// - Exact phases from S2's Sun-to-Moon vector (`moonSunward`) with Lommel-Seeliger lunar regolith reflectance
// - Subtle Earthshine on the unlit hemisphere proportional to (1 - illumination)
// - Real S2 penumbral & copper-red umbral lunar eclipses
// - Physical atmospheric extinction + foreground sky in-scattering so the daytime Moon sits naturally behind blue sky.
export function createMoonMesh(parent: Object3D, sky: SkyNodes) {
  const { texture: moonTex } = getMoonTexture();
  const geometry = new SphereGeometry(1, 48, 32, -Math.PI / 2);

  const moonSunward = uniform(new Vector3(1, 0, 0));
  const moonRight = uniform(new Vector3(1, 0, 0));
  const moonUp = uniform(new Vector3(0, 1, 0));
  const moonAngRadius = uniform(0.0046);
  const moonIllum = uniform(0.5);
  const eclipsePenumbra = uniform(0);
  const eclipseUmbra = uniform(0);

  const material = new MeshBasicNodeMaterial({
    transparent: true,
    depthTest: true,
    depthWrite: false,
    depthFunc: LessEqualDepth,
    fog: false,
  });

  // Orient sphere on the infinite sky sphere at exact angular radius `moonAngRadius`, flattened slightly by
  // differential atmospheric refraction near the horizon, placed at reversed-depth far z=0.
  material.vertexNode = Fn(() => {
    const p = positionLocal;
    const lowMoon = smoothstep(0.085, 0.0, max(sky.skyMoon.y, 0)).mul(sky.atmosphereScale);
    const py = p.y.mul(float(1).sub(lowMoon.mul(0.18)));
    const worldOffset = moonRight.mul(p.x).add(moonUp.mul(py)).sub(sky.skyMoon.mul(p.z));
    const dist = float(1).div(max(moonAngRadius, 0.001));
    const dir = sky.skyMoon.mul(dist).add(worldOffset);
    const viewPos = cameraViewMatrix.mul(vec4(dir, 0)).xyz;
    const clip = cameraProjectionMatrix.mul(vec4(viewPos, 1));
    return select(viewPos.z.lessThan(-0.001), vec4(clip.xy, float(0), clip.w), vec4(0, 0, -2, 1));
  })();

  material.colorNode = Fn(() => {
    const nLocal = normalLocal.normalize();
    const nWorld = normalize(moonRight.mul(nLocal.x).add(moonUp.mul(nLocal.y)).sub(sky.skyMoon.mul(nLocal.z)));
    const viewDir = sky.skyMoon.negate();

    const ndl = max(dot(nWorld, moonSunward), 0);
    const ndv = max(dot(nWorld, viewDir), 0.01);
    const lommel = ndl.div(ndl.add(ndv).add(0.06)).mul(1.85);
    const regolith = mix(ndl, lommel, 0.65);

    const albedo = pow(max(texture(moonTex, uv()).rgb, vec3(0.01)), vec3(0.85));

    const penDim = clamp(eclipsePenumbra, 0, 1).mul(0.55).oneMinus();
    const umbra = clamp(eclipseUmbra, 0, 1);
    const sunlitTint = mix(vec3(1.0, 0.98, 0.94), vec3(0.62, 0.11, 0.03), umbra).mul(mix(penDim, float(0.22), umbra));
    const earthshine = vec3(0.65, 0.78, 1.0).mul(float(1).sub(moonIllum)).mul(0.045).mul(pow(ndv, 0.4));

    const trans = skyTransmittance(sky, sky.skyMoon);
    const foregroundAir = sampleSkyLut(sky, sky.skyMoon);
    // Bright lunar surface radiance (full Moon is mag -12.74, far brighter than Sirius/Venus) + foreground sky air.
    const surface = albedo.mul(regolith.mul(sunlitTint).mul(4.8).add(earthshine)).mul(trans).add(foregroundAir);

    const dip = horizonDip(sky);
    const above = smoothstep(dip.sub(0.008), dip.add(0.008), sky.skyMoon.y);
    return vec4(surface, above);
  })();

  const mesh = new Mesh(geometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -9;
  parent.add(mesh);

  const upRef = new Vector3();
  const rVec = new Vector3();
  const uVec = new Vector3();

  return {
    update(celestial: CelestialFrame | undefined) {
      // Share exact spherical horizon dip with shader & Daylight so stratospheric views never hard-clip at -0.05 (DREV-048).
      if (!celestial || !isMoonVisibleAboveHorizon(sky.skyMoon.value.y, sky.eyeAltitude.value, sky.sphereRadius.value, celestial.moonAngularRadius)) {
        mesh.visible = false;
        return;
      }
      mesh.visible = true;
      moonSunward.value.set(...celestial.moonSunward).normalize();
      moonIllum.value = celestial.moonIllumination;
      moonAngRadius.value = Math.max(0.0038, celestial.moonAngularRadius);
      eclipsePenumbra.value = celestial.lunarEclipsePenumbra;
      eclipseUmbra.value = celestial.lunarEclipseUmbra;

      // Right-handed Moon basis (moonRight, moonUp, -skyMoon) so FrontSide faces Earth with north along J2000 +Z.
      const m = sky.skyMoon.value;
      upRef.copy(sky.celestialZ.value);
      if (Math.abs(upRef.dot(m)) > 0.98) upRef.set(0, 1, 0);
      rVec.crossVectors(m, upRef).normalize();
      uVec.crossVectors(rVec, m).normalize();
      moonRight.value.copy(rVec);
      moonUp.value.copy(uVec);
    },
    dispose() {
      parent.remove(mesh);
      geometry.dispose();
      material.dispose();
    },
  };
}
