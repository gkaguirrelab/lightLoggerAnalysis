/* The browser handles navigation and controls only. Python owns every cleaning
   calculation and draws the original Matplotlib figure inside the iframe. */
"use strict";

const chooseDirectoryButton = document.getElementById("choose-directory");
const selectedDirectory = document.getElementById("selected-directory");
const subjectSelect = document.getElementById("subject");
const activitySelect = document.getElementById("activity");
const recordingSelect = document.getElementById("recording");
const parameterForm = document.getElementById("parameter-form");
const parameterFields = document.getElementById("parameter-fields");
const applyButton = document.getElementById("apply-button");
const saveButton = document.getElementById("save-button");
const resetButton = document.getElementById("reset-button");
const plotFrame = document.getElementById("plot-frame");
const statusText = document.getElementById("status");
const previewState = document.getElementById("preview-state");

let recordingTree = {};
let parameterLabels = {};
let savedParameters = null;
let plottedParameters = null;
let requestInProgress = false;
let saveInProgress = false;

function showStatus(message, isError = false) {
    // Text content also keeps filenames and server errors out of HTML markup.
    statusText.textContent = message;
    statusText.hidden = !message;
    statusText.classList.toggle("error", isError);
}

function setBusy(isBusy) {
    // Disable navigation while a request runs so a late response cannot attach
    // one recording's settings or figure to a different selected recording.
    requestInProgress = isBusy;
    chooseDirectoryButton.disabled = isBusy;
    for (const select of [subjectSelect, activitySelect, recordingSelect]) {
        select.disabled = isBusy || select.options.length === 0;
    }
    parameterFields.disabled = isBusy || savedParameters === null;
    updateApplyState();
    resetButton.disabled = isBusy || savedParameters === null;
    applyButton.classList.toggle("loading", isBusy && !saveInProgress);
    applyButton.setAttribute("aria-busy", String(isBusy));
    applyButton.textContent = isBusy && !saveInProgress ? "Calculating…" : "Apply & replot";
}

function parametersDiffer(left, right) {
    return !left || !right || Object.keys(parameterLabels).some(name =>
        JSON.stringify(left[name]) !== JSON.stringify(right[name]));
}

function updateApplyState() {
    const dirty = plottedParameters !== null && parametersDiffer(collectParameters(), plottedParameters);
    applyButton.disabled = requestInProgress || !dirty;
    saveButton.disabled = requestInProgress || saveInProgress || !plottedParameters || dirty ||
        !parameterForm.checkValidity() || !parametersDiffer(plottedParameters, savedParameters);
    if (!requestInProgress && plottedParameters) {
        previewState.textContent = dirty ? "Unapplied changes" :
            (parametersDiffer(plottedParameters, savedParameters) ? "Adjusted preview" : "Saved settings");
    }
}

// Keep navigation locked until both saved outputs have been written.
function setSaveBusy(isBusy) {
    saveInProgress = isBusy;
    saveButton.classList.toggle("loading", isBusy);
    saveButton.setAttribute("aria-busy", String(isBusy));
    saveButton.textContent = isBusy ? "Saving…" : "Save New Setting and Plot";
    setBusy(isBusy);
}

function loadFigure(url) {
    return new Promise((resolve, reject) => {
        const timer = setTimeout(() => finish(new Error("The plot took too long to load. Please apply again.")), 60000);
        function finish(error) {
            clearTimeout(timer);
            window.removeEventListener("message", onMessage);
            error ? reject(error) : resolve();
        }
        function onMessage(event) {
            if (event.origin === location.origin && event.source === plotFrame.contentWindow &&
                event.data?.type === "eye-plot-ready" && event.data.path === new URL(url, location.href).pathname) finish();
        }
        window.addEventListener("message", onMessage);
        plotFrame.src = url;
        plotFrame.hidden = false;
    });
}

async function postRequest(path, body) {
    const response = await fetch(path, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body),
    });
    const result = await response.json();
    if (!response.ok) throw new Error(result.error || `Request failed (${response.status}).`);
    return result;
}

function fillSelect(select, values) {
    select.replaceChildren(...values.map(value => new Option(value, value)));
    select.disabled = values.length === 0;
}

function fillActivities() {
    fillSelect(activitySelect, Object.keys(recordingTree[subjectSelect.value] || {}));
    fillRecordings();
}

function fillRecordings() {
    fillSelect(recordingSelect, recordingTree[subjectSelect.value]?.[activitySelect.value] || []);
}

// Group related controls without changing the metadata names sent to Python.
// Bounds retain their endpoints; spike detection uses a strict > comparison.
const parameterGroups = [
    { title: "Pupil diameter (mm)", note: "Discard pupil measurements below Low or above High. Values exactly at either bound are kept.",
      fields: [["pupil_diameter_thresholds", "Low", 0], ["pupil_diameter_thresholds", "High", 1]] },
    { title: "Sudden eye changes (mm/sample)", note: "Mark sudden changes between consecutive samples as spikes when larger than these limits. Equality is allowed.",
      fields: [["pupil_change_threshold", "Pupil"], ["aperture_change_threshold", "Mean aperture"]] },
    { title: "Gaze position bounds (px)", note: "Discard gaze outside the image: below 0 or above the X/Y limit. Both endpoints are kept.",
      fields: [["gaze_x_upper_bound", "X maximum"], ["gaze_y_upper_bound", "Y maximum"]] },
    { title: "Blink padding (ns)", note: "Extend each blink by these amounts before and after it. Samples at both extended endpoints are included. 1,000,000 ns = 1 ms.",
      fields: [["blink_pre_ns", "Before"], ["blink_post_ns", "After"]] },
    { title: "Fill limits (seconds)", note: "Fill short tracking losses up to the general limit. A missing stretch overlapping a blink uses the longer blink limit.",
      fields: [["max_general_gap_s", "Other gaps"], ["max_blink_gap_s", "Blink gaps"]] },
    { title: "Blink merging (seconds)", note: "Join padded blinks separated by no more than this interval. Gaze is removed throughout merged blinks.",
      fields: [["min_inter_blink_s", "Maximum interval"]] },
    { title: "Pupil blink detection", note: "Detect brief pupil drops with rapid constriction or recovery and a return toward the local baseline.",
      fields: [["baseline_win_s", "Baseline window (s)"], ["vel_smooth_s", "Velocity smoothing (s)"],
        ["drop_thresh_mm", "Minimum drop (mm)"], ["max_transient_s", "Maximum duration (s)"],
        ["vel_down_thresh_mms", "Closing velocity (mm/s)"], ["vel_up_thresh_mms", "Recovery velocity (mm/s)"],
        ["vel_pad_s", "Velocity padding (s)"], ["return_win_s", "Recovery window (s)"], ["return_tol_mm", "Recovery tolerance (mm)"]] },
    { title: "Closed eyelid detection", note: "Detect sustained low mean aperture even when no native blink is reported.",
      fields: [["aperture_blink_thresh_mm", "Aperture threshold (mm)"], ["min_aperture_blink_dur_s", "Minimum duration (s)"]] },
    { title: "Partial blink detection", note: "Require rapid closing and reopening, followed by recovery toward the open-lid baseline.",
      fields: [["ap_baseline_win_s", "Baseline window (s)"], ["ap_vel_smooth_s", "Velocity smoothing (s)"],
        ["ap_drop_thresh_mm", "Minimum drop (mm)"], ["ap_cand_bridge_s", "Bridge within dip (s)"],
        ["ap_min_transient_s", "Minimum duration (s)"], ["ap_max_transient_s", "Maximum duration (s)"],
        ["ap_vel_down_thresh_mms", "Closing velocity (mm/s)"], ["ap_vel_up_thresh_mms", "Reopening velocity (mm/s)"],
        ["ap_vel_pad_s", "Velocity padding (s)"], ["ap_return_win_s", "Recovery window (s)"], ["ap_return_tol_mm", "Recovery tolerance (mm)"]] },
    { title: "Window sizes (samples)", note: "Mask width extends rejected regions to neighboring samples. Smoothing width reduces short fluctuations. Both are at least 1; smoothing must be odd.",
      fields: [["dilation_samples", "Mask width"], ["smoothing_samples", "Smoothing width"]] },
];

function displayParameters(parameters) {
    // Every input has a visible label, including separate low/high bounds.
    // The data-parameter attribute preserves the existing request format.
    parameterFields.replaceChildren();
    const integerParameters = ["blink_pre_ns", "blink_post_ns", "gaze_x_upper_bound",
        "gaze_y_upper_bound", "dilation_samples"];
    for (const group of parameterGroups) {
        const section = document.createElement("div");
        section.className = "parameter-group";
        const title = document.createElement("h3");
        title.textContent = group.title;
        section.append(title);
        const inputs = document.createElement("div");
        inputs.className = group.fields.length === 2 ? "parameter-pair" : "parameter-single";
        for (const [name, labelText, index = 0] of group.fields) {
            const field = document.createElement("div");
            const label = document.createElement("label");
            label.textContent = labelText;
            label.htmlFor = `${name}-${index}`;
            const input = document.createElement("input");
            input.id = label.htmlFor;
            input.type = "number";
            input.required = true;
            if (!["vel_down_thresh_mms", "ap_vel_down_thresh_mms"].includes(name)) {
                input.min = ["dilation_samples", "smoothing_samples"].includes(name) ? "1" : "0";
            }
            input.step = name === "smoothing_samples" ? "2" :
                (integerParameters.includes(name) ? "1" : "any");
            input.value = Array.isArray(parameters[name]) ? parameters[name][index] : parameters[name];
            input.dataset.parameter = name;
            input.setAttribute("aria-label", `${group.title}: ${labelText}`);
            field.append(label, input);
            inputs.append(field);
        }
        const note = document.createElement("p");
        note.className = "parameter-note";
        note.textContent = group.note;
        section.append(inputs, note);
        parameterFields.append(section);
    }
}

function collectParameters() {
    // Preserve the pupil-bound pair while sending all other fields as scalars.
    const parameters = {};
    for (const name of Object.keys(parameterLabels)) {
        const values = [...parameterFields.querySelectorAll(`[data-parameter="${name}"]`)]
            .map(input => Number(input.value));
        parameters[name] = values.length === 2 ? values : values[0];
    }
    return parameters;
}

async function showRecording(parameters = null) {
    if (requestInProgress || !recordingSelect.value) return;
    const selection = {
        subject: subjectSelect.value,
        activity: activitySelect.value,
        recording: recordingSelect.value,
        parameters,
    };
    // A new recording must never show the previous recording's plot or controls.
    if (parameters === null) {
        savedParameters = null;
        plottedParameters = null;
        parameterFields.replaceChildren();
        plotFrame.hidden = true;
        plotFrame.removeAttribute("src");
        document.getElementById("empty-state").hidden = false;
        previewState.textContent = "Loading recording";
    }
    previewState.hidden = false;
    setBusy(true);
    document.getElementById("recording-title").textContent =
        `${selection.subject} / ${selection.activity} / ${selection.recording}`;
    showStatus("Running the Python cleaner and preparing the comparison…");
    try {
        const result = await postRequest("/api/plot", selection);
        savedParameters = result.saved_parameters;
        displayParameters(result.parameters);
        await loadFigure(result.figure_url);
        plottedParameters = result.parameters;
        document.getElementById("empty-state").hidden = true;
        const changed = Object.keys(savedParameters).some(name =>
            JSON.stringify(savedParameters[name]) !== JSON.stringify(result.parameters[name]));
        previewState.textContent = changed ? "Adjusted preview" : "Saved settings";
        showStatus("");
    } catch (error) {
        if (savedParameters === null) previewState.textContent = "Unable to load";
        showStatus(error.message, true);
    } finally {
        setBusy(false);
    }
}

chooseDirectoryButton.addEventListener("click", async () => {
    if (requestInProgress) return;
    setBusy(true);
    showStatus("Choose a folder in the system dialog…");
    let directoryLoaded = false;
    try {
        const result = await postRequest("/api/choose-directory", {});
        if (result.cancelled) {
            showStatus("");
            return;
        }
        selectedDirectory.textContent = result.directory;
        selectedDirectory.hidden = false;
        recordingTree = result.subjects;
        fillSelect(subjectSelect, Object.keys(recordingTree));
        fillActivities();
        directoryLoaded = true;
    } catch (error) {
        showStatus(error.message, true);
    } finally {
        setBusy(false);
    }
    if (directoryLoaded) await showRecording();
});

subjectSelect.addEventListener("change", () => { fillActivities(); showRecording(); });
activitySelect.addEventListener("change", () => { fillRecordings(); showRecording(); });
recordingSelect.addEventListener("change", () => showRecording());
parameterForm.addEventListener("submit", event => {
    event.preventDefault();
    if (!applyButton.disabled && parameterForm.reportValidity()) showRecording(collectParameters());
});
saveButton.addEventListener("click", async () => {
    if (saveButton.disabled || requestInProgress) return;
    setSaveBusy(true);
    showStatus("Saving settings and regenerating the full-view PDF…");
    try {
        const result = await postRequest("/api/save", {
            subject: subjectSelect.value,
            activity: activitySelect.value,
            recording: recordingSelect.value,
            parameters: plottedParameters,
        });
        savedParameters = result.saved_parameters;
        showStatus("Saved eye_cleaning_metadata.pkl and eye_cleaned_vs_raw.pdf.");
    } catch (error) {
        showStatus(error.message, true);
    } finally {
        setSaveBusy(false);
    }
});
resetButton.addEventListener("click", () => {
    if (requestInProgress || !savedParameters) return;
    displayParameters(savedParameters);
    updateApplyState();
    if (parametersDiffer(savedParameters, plottedParameters)) showRecording(savedParameters);
});
parameterForm.addEventListener("input", updateApplyState);

// Read optional startup configuration, then let the user choose when to load.
fetch("/api/config").then(response => {
    if (!response.ok) throw new Error("Unable to read viewer configuration.");
    return response.json();
}).then(configuration => {
    parameterLabels = configuration.labels;
}).catch(error => showStatus(error.message, true));
