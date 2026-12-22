const WORKER_URL = new URL("./worker.js", import.meta.url);

export class MicrocosmStaleError extends Error {
    constructor() {
        super("The simulation was reset before this call was answered.");
        this.name = "MicrocosmStaleError";
    }
}

const rebuildError = ({ name, message, stack }) => {
    const error = new Error(message);
    error.name = name;
    if (stack) error.stack = stack;
    return error;
};

const loadError = (event) => new Error(event.message
    ? `The simulation worker failed: ${event.message} (${event.filename}:${event.lineno})`
    : `The simulation worker could not be loaded from ${WORKER_URL.href}. Check that this file and the modules it imports are available.`);

export class MicrocosmClient {
    constructor(options = {}) {
        this._onFatal = options.onFatal || null;
        this._view = options.view || {};
        this._worker = null;
        this._ready = false;
        this._running = false;
        this._epoch = 0;
        this._version = "";
        this._stats = null;
        this._pendingFrame = null;
        this._calls = new Map();
        this._nextCallId = 1;
        this._start = null;
    }

    get ready() { return this._ready; }
    get version() { return this._version; }
    get stats() { return this._stats; }
    get epoch() { return this._epoch; }

    reset(config) {
        this._epoch++;
        this._rejectOpen(new MicrocosmStaleError());
        if (!this._ready) return this._startWorker(config);
        this._releasePending();
        return this.call("reset", this._epoch, config);
    }

    setRunning(running) {
        if (running === this._running) return;
        this._running = running;
        this._post({ type: "run", running });
    }

    step() { this._post({ type: "step" }); }

    setView(view) {
        this._view = view;
        this._post({ type: "view", view });
    }

    call(method, ...args) {
        if (!this._ready) return Promise.reject(new Error("The simulation is not running. Press Reset to start it again."));
        const id = this._nextCallId++;
        return new Promise((resolve, reject) => {
            this._calls.set(id, { resolve, reject });
            this._post({ type: "call", id, method, args });
        });
    }

    takeFrame() {
        const frame = this._pendingFrame;
        this._pendingFrame = null;
        if (frame && frame.stats) this._stats = frame.stats;
        return frame;
    }

    releaseFrame(frame) { this._post({ type: "release", buffer: frame.buffer }, [frame.buffer]); }

    destroy() {
        this._stopWorker();
        this._rejectOpen(new MicrocosmStaleError());
    }

    _startWorker(config) {
        this._stopWorker();
        const worker = new Worker(WORKER_URL, { type: "module" });
        this._worker = worker;
        worker.onmessage = (event) => { if (worker === this._worker) this._receive(event.data); };
        worker.onerror = (event) => { if (worker === this._worker) { event.preventDefault(); this._fail(loadError(event)); } };
        return new Promise((resolve, reject) => {
            this._start = { resolve, reject };
            this._post({ type: "init", epoch: this._epoch, config, view: this._view });
            if (this._running) this._post({ type: "run", running: true });
        });
    }

    _stopWorker() {
        if (this._worker) this._worker.terminate();
        this._worker = null;
        this._ready = false;
        this._pendingFrame = null;
    }

    _post(message, transfer = []) { if (this._worker) this._worker.postMessage(message, transfer); }

    _receive(message) {
        switch (message.type) {
            case "ready":
                this._ready = true;
                this._version = message.version;
                this._start.resolve();
                this._start = null;
                break;
            case "frame":
                if (message.epoch === this._epoch) this._pendingFrame = message;
                else this.releaseFrame(message);
                break;
            case "reply": {
                const call = this._calls.get(message.id);
                if (!call) break;
                this._calls.delete(message.id);
                if (message.error) call.reject(rebuildError(message.error));
                else call.resolve(message.result);
                break;
            }
            case "fatal": this._fail(rebuildError(message.error)); break;
        }
    }

    _releasePending() {
        if (this._pendingFrame) this.releaseFrame(this._pendingFrame);
        this._pendingFrame = null;
    }

    _rejectOpen(error) {
        const open = [...this._calls.values()];
        if (this._start) open.push(this._start);
        this._calls.clear();
        this._start = null;
        for (const { reject } of open) reject(error);
    }

    _fail(error) {
        this._stopWorker();
        this._rejectOpen(error);
        if (this._onFatal) this._onFatal(error);
    }
}
