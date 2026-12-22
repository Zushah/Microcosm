import { WasmGPU } from "https://cdn.jsdelivr.net/gh/Zushah/WasmGPU@0.11.0/release/WasmGPU.min.js";
import { MicrocosmClient, MicrocosmStaleError } from "./wasmgpu/client.js";
import { MicrocosmRenderer } from "./wasmgpu/render.js";
import { MicrocosmGUI } from "./wasmgpu/gui.js";
import { MicrocosmInteraction } from "./wasmgpu/interact.js";

const SEED_QUERY_PARAM = "seed";
const RATE_SAMPLE_INTERVAL_MS = 500;
const HUD_UPDATE_INTERVAL_MS = 200;

const gui = MicrocosmGUI.bind();

let client = null;
let renderer = null;
let interaction = null;
let paused = false;
let animationFrameId = null;
let guiStale = false;
let hoverStale = false;
let lastFrameMs = performance.now();
let lastHudUpdateMs = 0;
let drawnEpoch = null;
let drawnTick = 0;
let rateSample = { ms: performance.now(), tick: 0, frames: 0 };
let fpsValue = 0;
let tpsValue = 0;
let fallbackCanvasExpanded = false;
let startupInfoMathRendered = false;

const startupInfoUI = { modal: null, closeButton: null, openButton: null };

const normalizeSeedValue = (value) => { const text = `${value ?? ""}`.trim(); return text !== "" ? text : "42"; };

const initialSeed = () => normalizeSeedValue(new URL(window.location.href).searchParams.get(SEED_QUERY_PARAM));

const seedUrl = (seed) => { const url = new URL(window.location.href); url.searchParams.set(SEED_QUERY_PARAM, seed); return url; };

const buildConfig = () => ({ seed: normalizeSeedValue(gui.seed || initialSeed()), width: 320, height: 240, initial_cells: 32 });

const updateGui = () => { guiStale = false; hoverStale = false; gui.update({ client, renderer, interaction, paused, fps: fpsValue, tps: tpsValue }); };

const requestGuiUpdate = () => { guiStale = true; };

const requestHoverUpdate = () => { hoverStale = true; };

const reportError = (error) => { if (!(error instanceof MicrocosmStaleError)) gui.setError(error); };

const guarded = (action) => async (...args) => { try { await action(...args); } catch (error) { reportError(error); } };

const canvasFullscreenActive = () => Boolean(gui.visualPanel && document.fullscreenElement === gui.visualPanel);

const canvasExpandedActive = () => canvasFullscreenActive() || fallbackCanvasExpanded;

const refreshCanvasViewport = (options = {}) => {
    if (!renderer || !renderer.hasWorld) return;
    requestAnimationFrame(() => {
        try {
            if (options.fit !== false) renderer.fitView({ saveState: true });
            else renderer.resize(true);
            renderer.render();
            updateGui();
        } catch (error) { gui.setError(error); }
    });
};

const setFallbackCanvasExpanded = (active) => {
    fallbackCanvasExpanded = !!active;
    if (gui.visualPanel) gui.visualPanel.classList.toggle("isExpanded", fallbackCanvasExpanded);
    document.body.classList.toggle("isCanvasExpanded", fallbackCanvasExpanded);
    gui.setFullscreen(canvasExpandedActive());
    refreshCanvasViewport({ fit: true });
};

const handleFullscreenChange = () => {
    if (fallbackCanvasExpanded && canvasFullscreenActive()) setFallbackCanvasExpanded(false);
    gui.setFullscreen(canvasExpandedActive());
    refreshCanvasViewport({ fit: true });
};

const toggleCanvasFullscreen = async () => {
    if (!gui.visualPanel) return;
    gui.clearError();
    if (canvasFullscreenActive()) { if (document.exitFullscreen) await document.exitFullscreen(); return; }
    if (fallbackCanvasExpanded) { setFallbackCanvasExpanded(false); return; }
    if (gui.visualPanel.requestFullscreen) { try { await gui.visualPanel.requestFullscreen(); return; } catch (error) { setFallbackCanvasExpanded(true); return; } }
    setFallbackCanvasExpanded(true);
};

const refreshAfterGenomeEdit = (result) => {
    gui.setGenomeEditResult(result);
    gui.forceRefreshDetails();
    interaction.refreshSelection();
    requestGuiUpdate();
};

const applySelectedGenomePatch = async (patch) => {
    if (!client || !client.ready || !interaction) throw new Error("Genome patch requires a running simulation and selected cell.");
    if (interaction.selectedCellId == null) throw new Error("Select a live cell before applying a genome patch.");
    gui.clearError();
    refreshAfterGenomeEdit(await client.call("applyCellGenomePatch", interaction.selectedCellId, patch));
};

const applyGenomeBrushAtSelection = async (patch) => {
    if (!client || !client.ready || !interaction) throw new Error("Genome brush requires a running simulation and selected tile.");
    const tile = interaction.selectedTile || interaction.hoverTile;
    if (!tile) throw new Error("Select or hover a tile before applying a genome brush from the GUI.");
    gui.clearError();
    const brush = interaction.brush;
    refreshAfterGenomeEdit(await client.call("applyGenomeBrush", tile.x, tile.y, brush.width, brush.height, patch));
};

const updateRunning = () => { if (client) client.setRunning(!paused && !document.hidden); };

const startWorld = async (config) => {
    interaction.resetWorld();
    sendViewChange();
    const created = client.reset(config);
    gui.clearGenomeEditResult();
    gui.forceRefreshDetails();
    try { await created; }
    catch (error) {
        if (client.ready && !(error instanceof MicrocosmStaleError)) drawnEpoch = client.epoch;
        throw error;
    }
    gui.setStatus("");
};

const resetWorld = async () => {
    if (!client || !renderer) return;
    gui.clearError();
    const config = buildConfig();
    await startWorld(config);
    window.history.replaceState(null, "", seedUrl(config.seed).toString());
};

const setPaused = (value) => {
    paused = !!value;
    if (renderer) renderer.setPausedVisualState(paused);
    gui.setPaused(paused);
    updateRunning();
    requestGuiUpdate();
};

const stepOnce = () => {
    if (!client || !client.ready) return;
    gui.clearError();
    setPaused(true);
    client.step();
};

const applyDisplayMode = (mode) => {
    if (!renderer) return;
    gui.clearError();
    renderer.setDisplayMode(mode);
    requestGuiUpdate();
};

const renderStartupInfoMath = () => {
    if (!startupInfoUI.modal || startupInfoMathRendered) return;
    if (typeof window.renderMathInElement !== "function") return;
    window.renderMathInElement(startupInfoUI.modal, { delimiters: [{ left: "$$", right: "$$", display: true }, { left: "\\(", right: "\\)", display: false }], throwOnError: false });
    startupInfoMathRendered = true;
};

const openStartupInfoModal = () => {
    if (!startupInfoUI.modal) return;
    startupInfoUI.modal.hidden = false;
    startupInfoUI.modal.setAttribute("aria-hidden", "false");
    renderStartupInfoMath();
};

const closeStartupInfoModal = () => {
    if (!startupInfoUI.modal) return;
    startupInfoUI.modal.hidden = true;
    startupInfoUI.modal.setAttribute("aria-hidden", "true");
};

startupInfoUI.modal = document.getElementById("startupInfoModal");
startupInfoUI.closeButton = document.getElementById("startupInfoClose");
startupInfoUI.openButton = document.getElementById("infoButton");
if (startupInfoUI.modal) {
    startupInfoUI.modal.hidden = true; startupInfoUI.modal.setAttribute("aria-hidden", "true"); openStartupInfoModal();
    if (typeof window.renderMathInElement !== "function") window.addEventListener("load", () => renderStartupInfoMath(), { once: true });
    startupInfoUI.modal.addEventListener("click", (event) => { if (event.target === startupInfoUI.modal) closeStartupInfoModal(); });
}
if (startupInfoUI.closeButton) startupInfoUI.closeButton.addEventListener("click", () => closeStartupInfoModal());
if (startupInfoUI.openButton) startupInfoUI.openButton.addEventListener("click", () => openStartupInfoModal());

const sendViewChange = () => {
    const view = renderer.takeViewChange();
    if (view) client.setView(view);
};

const restartRateSample = (nowMs) => { rateSample = { ms: nowMs, tick: drawnTick, frames: 0 }; };

const drawNewFrame = (nowMs) => {
    const next = client.takeFrame();
    if (!next) return;
    try { renderer.updateFromFrame(next); }
    finally { client.releaseFrame(next); }
    drawnTick = next.tick;
    if (next.epoch !== drawnEpoch) {
        drawnEpoch = next.epoch;
        gui.resetAnalysis();
        renderer.fitView({ saveState: true });
        tpsValue = 0;
        restartRateSample(nowMs);
        requestGuiUpdate();
    }
    if (paused && next.stats) requestGuiUpdate();
};

const frame = (nowMs) => {
    animationFrameId = requestAnimationFrame(frame);
    const elapsedMs = Math.min(200, nowMs - lastFrameMs);
    lastFrameMs = nowMs;
    try {
        sendViewChange();
        drawNewFrame(nowMs);
        if (!renderer.hasWorld) return;
        renderer.render(elapsedMs / 1000);
        rateSample.frames++;
        const sampleMs = nowMs - rateSample.ms;
        if (sampleMs >= RATE_SAMPLE_INTERVAL_MS) {
            fpsValue = rateSample.frames * 1000 / sampleMs;
            tpsValue = (drawnTick - rateSample.tick) * 1000 / sampleMs;
            restartRateSample(nowMs);
        }
        if (nowMs - lastHudUpdateMs >= HUD_UPDATE_INTERVAL_MS) {
            lastHudUpdateMs = nowMs;
            interaction.refreshSelection();
            requestGuiUpdate();
        }
        if (guiStale) updateGui();
        else if (hoverStale) {
            hoverStale = false;
            gui.updateHover(interaction);
        }
    } catch (error) {
        setPaused(true);
        gui.setError(error);
    }
};

const handleVisibilityChange = () => {
    updateRunning();
    if (!document.hidden) restartRateSample(performance.now());
};

const init = async () => {
    try {
        gui.setStatus("Loading WasmGPU renderer and Microcosm WebAssembly...");
        const seed = initialSeed();
        gui.seed = seed;
        window.history.replaceState(null, "", seedUrl(seed).toString());
        renderer = await MicrocosmRenderer.create({
            WasmGPU,
            canvas: gui.canvas,
            displayMode: gui.displayMode
        });
        client = new MicrocosmClient({
            view: renderer.view,
            onFatal: (error) => { setPaused(true); gui.setError(error); }
        });
        interaction = MicrocosmInteraction.create({
            client,
            renderer,
            canvas: gui.canvas,
            mode: gui.mode,
            brush: gui.brushOptions,
            genomePatch: () => gui.genomeBrushPatchDraft,
            onError: reportError,
            onChange: requestGuiUpdate,
            onHover: requestHoverUpdate,
            onMutation: (event) => {
                if (event.type === "genome-brush") {
                    gui.setGenomeEditResult(event.result);
                    gui.forceRefreshDetails();
                }
                requestGuiUpdate();
            }
        });
        gui.setBrushOptions(interaction.brush);
        gui.setPaused(paused);
        updateRunning();
        animationFrameId = requestAnimationFrame(frame);
    } catch (error) {
        if (interaction) { interaction.destroy(); interaction = null; }
        if (client) { client.destroy(); client = null; }
        if (renderer) { renderer.destroy(); renderer = null; }
        gui.setError(error);
        return;
    }
    await guarded(startWorld)(buildConfig());
};

gui.bindControls({
    pause: guarded(() => setPaused(!paused)),
    step: guarded(stepOnce),
    reset: guarded(resetWorld),
    info: guarded(openStartupInfoModal),
    displayMode: guarded(applyDisplayMode),
    mode: guarded((mode) => { if (interaction) interaction.setMode(mode); }),
    brush: guarded((options) => { if (interaction) interaction.setBrushOptions(options); }),
    brushPreview: guarded((options) => { if (interaction) interaction.setBrushOptions(options); }),
    clearSelection: guarded(() => { if (interaction) interaction.clearSelection(); }),
    clearLineage: guarded(() => { if (interaction) interaction.clearLineageSelection(); }),
    refreshDetails: requestGuiUpdate,
    detailsLoaded: requestGuiUpdate,
    fitView: guarded(() => { if (renderer) renderer.fitView({ saveState: true }); }),
    fullscreen: guarded(toggleCanvasFullscreen),
    applyGenomePatch: guarded(applySelectedGenomePatch),
    applyGenomeBrush: guarded(applyGenomeBrushAtSelection),
    selectLineage: guarded((lineageId) => { if (interaction) interaction.selectLineage(lineageId); })
});

document.addEventListener("fullscreenchange", handleFullscreenChange);
document.addEventListener("visibilitychange", handleVisibilityChange);

window.addEventListener("beforeunload", () => {
    document.removeEventListener("fullscreenchange", handleFullscreenChange);
    document.removeEventListener("visibilitychange", handleVisibilityChange);
    if (animationFrameId !== null) cancelAnimationFrame(animationFrameId);
    if (interaction) interaction.destroy();
    if (renderer) renderer.destroy();
    if (client) client.destroy();
});

init();
