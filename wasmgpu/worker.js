import { MicrocosmRuntime } from "./runtime.js";

const STEP_MS = 10;
const MAX_DEBT_MS = 60;
const STATS_INTERVAL_MS = 200;
const INITIAL_FRAME_BYTES = 1 << 19;
const FRAME_SECTIONS = Object.freeze([
    ["tiles", "tileField"],
    ["positions", "cellPointData"],
    ["scales", "cellScaleData"],
    ["colors", "cellRgba"]
]);
const CELL_COLUMNS = Object.freeze({
    radius: "cellRadius",
    energy: "cellEnergy",
    age: "cellAgeSeconds",
    enzymes: "cellEnzymeCount",
    generation: "cellGeneration"
});

let runtime = null;
let failed = false;
let epoch = 0;

let running = false;
let scheduled = false;
let clockMs = 0;
let debtMs = 0;

let view = {};
let viewStale = false;
let frameBuffer = new ArrayBuffer(INITIAL_FRAME_BYTES);
let frameDirty = false;
let statsWanted = false;
let statsCurrent = false;
let lastStatsMs = 0;

const describeError = (error) => error instanceof Error ? { name: error.name, message: error.message, stack: error.stack } : { name: "Error", message: String(error), stack: "" };

const isTrap = (error) => error instanceof WebAssembly.RuntimeError;

const fail = (error) => {
    failed = true;
    running = false;
    runtime = null;
    self.postMessage({ type: "fatal", error: describeError(error) });
};

const requestFrame = (options = {}) => {
    frameDirty = true;
    if (options.stats) statsWanted = true;
};

const sendFrame = () => {
    if (!runtime || !frameDirty || !frameBuffer) return;
    if (viewStale) runtime.setRenderView(view);
    else runtime.refreshRenderBuffers();
    viewStale = false;
    let stats = null;
    const nowMs = performance.now();
    if (statsWanted || (running && nowMs - lastStatsMs >= STATS_INTERVAL_MS)) {
        stats = statsCurrent ? runtime.stats : runtime.refreshStats();
        statsWanted = false;
        statsCurrent = true;
        lastStatsMs = nowMs;
    }
    const arrays = FRAME_SECTIONS.map(([name, key]) => [name, runtime.array(key)]);
    const byteLength = arrays.reduce((total, [, array]) => total + array.byteLength, 0);
    let capacity = frameBuffer.byteLength;
    while (capacity < byteLength) capacity *= 2;
    const buffer = capacity === frameBuffer.byteLength ? frameBuffer : new ArrayBuffer(capacity);
    const sections = {};
    let byteOffset = 0;
    for (const [name, array] of arrays) {
        new Float32Array(buffer, byteOffset, array.length).set(array);
        sections[name] = { byteOffset, byteLength: array.byteLength };
        byteOffset += array.byteLength;
    }
    const { width, height } = runtime.stats;
    const { tileCount, cellCount, renderEpoch: tick } = runtime;
    frameBuffer = null;
    frameDirty = false;
    self.postMessage({ type: "frame", epoch, tick, width, height, tileCount, cellCount, displayMode: view.displayMode, stats, sections, buffer }, [buffer]);
};

const stepOnce = () => {
    runtime.step(1);
    statsCurrent = false;
    requestFrame();
};

const accrueDebt = () => {
    const nowMs = performance.now();
    debtMs = Math.min(MAX_DEBT_MS, debtMs + nowMs - clockMs);
    clockMs = nowMs;
};

const resetClock = () => {
    clockMs = performance.now();
    debtMs = 0;
};

const turn = () => {
    scheduled = false;
    if (!running || !runtime) return;
    try {
        accrueDebt();
        if (debtMs >= STEP_MS) {
            debtMs -= STEP_MS;
            stepOnce();
            sendFrame();
            accrueDebt();
        }
        schedule();
    } catch (error) { fail(error); }
};

const turnChannel = new MessageChannel();
turnChannel.port1.onmessage = turn;

const schedule = () => {
    if (scheduled || !running || !runtime) return;
    scheduled = true;
    if (debtMs >= STEP_MS) turnChannel.port2.postMessage(null);
    else setTimeout(turn, Math.ceil(STEP_MS - debtMs));
};

const part = (read) => {
    try { return { value: read() }; }
    catch (error) { if (isTrap(error)) throw error; return { error: error.message }; }
};

const afterEdit = (result) => {
    statsCurrent = true;
    requestFrame({ stats: true });
    return result;
};

const CALLS = Object.freeze({
    reset: (nextEpoch, config) => {
        epoch = nextEpoch;
        try {
            runtime.reset(config);
            viewStale = true;
            statsCurrent = true;
            resetClock();
        } finally { requestFrame({ stats: true }); }
    },
    selectAt: (tile, position) => {
        const pick = position ? part(() => runtime.pickCell(position.x, position.y).cell_id) : { value: null };
        const cellId = pick.value ?? null;
        return {
            tile: part(() => runtime.inspectTile(tile.x, tile.y)),
            cellId,
            cell: cellId === null ? null : part(() => runtime.inspectCell(cellId))
        };
    },
    inspectSelection: ({ hoverTile = null, selectedTile = null, selectedCellId = null }) => ({
        hoverTile: hoverTile && part(() => runtime.inspectTile(hoverTile.x, hoverTile.y)),
        selectedTile: selectedTile && part(() => runtime.inspectTile(selectedTile.x, selectedTile.y)),
        selectedCell: selectedCellId === null ? null : part(() => runtime.inspectCell(selectedCellId))
    }),
    inspectTile: (tile) => runtime.inspectTile(tile.x, tile.y),
    cellDetails: (cellId, fluxLimit) => ({
        detail: part(() => runtime.inspectCellDetail(cellId, { fluxLimit })),
        elements: part(() => runtime.inspectCellElements(cellId)),
        fluxes: part(() => runtime.inspectCellFluxes(cellId, { limit: fluxLimit }))
    }),
    inspectLineage: (lineageId) => runtime.inspectLineage(lineageId),
    listLineages: (limit) => runtime.listLineages({ limit }),
    cellColumn: (key) => {
        if (!Object.hasOwn(CELL_COLUMNS, key)) throw new Error(`Unknown cell column: ${key}`);
        return runtime.array(CELL_COLUMNS[key]).slice();
    },
    applyEnvalBrush: (x, y, width, height, delta) => { runtime.applyEnvalBrush(x, y, width, height, delta); afterEdit(); },
    applyGenomeBrush: (x, y, width, height, patch) => afterEdit(runtime.applyGenomeBrush(x, y, width, height, patch)),
    applyCellGenomePatch: (cellId, patch) => afterEdit(runtime.applyCellGenomePatch(cellId, patch))
});

const answer = ({ id, method, args }) => {
    try {
        if (!Object.hasOwn(CALLS, method)) throw new Error(`Unknown simulation call: ${method}`);
        if (!runtime) throw new Error("The simulation is not ready.");
        const result = CALLS[method](...args);
        self.postMessage({ type: "reply", id, result }, ArrayBuffer.isView(result) ? [result.buffer] : []);
    } catch (error) {
        if (isTrap(error)) throw error;
        self.postMessage({ type: "reply", id, error: describeError(error) });
    }
};

const init = async (message) => {
    epoch = message.epoch;
    view = message.view;
    viewStale = true;
    const created = await MicrocosmRuntime.create({ config: message.config });
    runtime = created;
    statsCurrent = true;
    requestFrame({ stats: true });
    self.postMessage({ type: "ready", version: runtime.version });
    resetClock();
    schedule();
    sendFrame();
};

const setRunning = (value) => {
    if (value === running) return;
    running = value;
    if (running) { resetClock(); schedule(); }
    else requestFrame({ stats: true });
};

const handle = (message) => {
    switch (message.type) {
        case "init": init(message).catch(fail); return;
        case "run": setRunning(message.running); break;
        case "step": if (runtime) { stepOnce(); requestFrame({ stats: true }); } break;
        case "view": view = message.view; viewStale = true; requestFrame(); break;
        case "release": frameBuffer = message.buffer; break;
        case "call": answer(message); break;
        default: throw new Error(`Unknown simulation message: ${message.type}`);
    }
    sendFrame();
};

self.onmessage = (event) => {
    if (failed) return;
    try { handle(event.data); }
    catch (error) { fail(error); }
};
