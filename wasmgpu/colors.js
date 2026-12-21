const NEUTRAL_RGB255 = Object.freeze([246, 246, 246]);
const LINEAR_TABLE_RESOLUTION = 1024;
const ENVAL_TABLE_RESOLUTION = 1025;

const clamp01 = (value) => Math.min(1, Math.max(0, value));

const blend = (target, intensity) => {
    const t = clamp01(intensity);
    return NEUTRAL_RGB255.map((neutral, channel) => (neutral + (target[channel] - neutral) * t) / 255);
};

const envalColor = (value) => {
    const v = Number.isFinite(value) ? value : 0;
    const mapped = Math.atan(v * 1.25) / (Math.PI * 0.5);
    const m = Math.min(1, Math.abs(mapped));
    const rgb = mapped >= 0
        ? [Math.floor(246 - 10 * m), Math.floor(246 - 92 * m), Math.floor(246 - 205 * m)]
        : [Math.floor(246 - 205 * m), Math.floor(246 - 118 * m), Math.floor(246 - 10 * m)];
    return rgb.map((channel) => channel / 255);
};

const symlog = (value, scale) => Math.sign(value) * Math.log1p(Math.abs(value) / scale.symlogLinThresh) / Math.log(scale.logBase);
const unsymlog = (x, scale) => Math.sign(x) * scale.symlogLinThresh * (Math.pow(scale.logBase, Math.abs(x)) - 1);
const valueAtPosition = (t, scale) => {
    if (scale.mode === "linear") return scale.domainMin + (scale.domainMax - scale.domainMin) * t;
    const a = symlog(scale.domainMin, scale), b = symlog(scale.domainMax, scale);
    return unsymlog(a + (b - a) * t, scale);
};

const paddedLinearScale = (min, max, resolution) => {
    const pad = (max - min) / (2 * (resolution - 1));
    return Object.freeze({ mode: "linear", clampMode: "none", domainMin: min - pad, domainMax: max + pad });
};

const linearView = (key, min, max, color) => Object.freeze({ key, resolution: LINEAR_TABLE_RESOLUTION, scale: paddedLinearScale(min, max, LINEAR_TABLE_RESOLUTION), color });

const elementView = (key, target) => linearView(key, 0, 10, (value) => blend(target, 1 - Math.exp(-Math.max(0, value))));

export const TILE_VIEWS = Object.freeze([
    Object.freeze({
        key: "enval",
        resolution: ENVAL_TABLE_RESOLUTION,
        scale: Object.freeze({ mode: "symlog", clampMode: "none", logBase: 10, symlogLinThresh: 0.05, domainMin: -256, domainMax: 256 }),
        color: envalColor
    }),
    linearView("occupancy", 0, 10, (value) => blend([46, 57, 72], 1 - Math.exp(-value))),
    linearView("total-elements", 0, 50, (value) => blend([69, 139, 186], 1 - Math.exp(-value * 0.2))),
    elementView("element-a", [66, 179, 89]),
    elementView("element-b", [65, 113, 210]),
    elementView("element-c", [45, 175, 190]),
    elementView("element-d", [217, 98, 69]),
    elementView("element-e", [216, 177, 49]),
    elementView("element-f", [166, 93, 192])
]);

export const TILE_VIEW_KEYS = Object.freeze(TILE_VIEWS.map((view) => view.key));

export const HIGHLIGHTS = Object.freeze([
    Object.freeze({ name: "brush", z: -0.3, color: Object.freeze([0.56, 0.26, 0.82]), alpha: 0.28 }),
    Object.freeze({ name: "hover", z: -0.2, color: Object.freeze([1, 1, 1]), alpha: 0.35 }),
    Object.freeze({ name: "selected", z: -0.1, color: Object.freeze([1, 0.55 / 0.65, 0.10 / 0.65]), alpha: 0.65 })
]);

export const buildTileColorTable = (view) => Array.from({ length: view.resolution }, (_, index) => [...view.color(valueAtPosition((index + 0.5) / view.resolution, view.scale)), 1]);
