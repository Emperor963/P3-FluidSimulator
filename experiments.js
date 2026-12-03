import { Particle, Simulator } from "./fluids.js";
import { FieldRenderer } from "./field-renderer.js";
import { experiment } from "./experiment-settings.js";
export { experiment };

const canvas = document.getElementById("canvas");
canvas.width = experiment.canvas.width;
canvas.height = experiment.canvas.height;
const context = canvas.getContext("2d");
const metricsLog = ["simulation_time,ensemble_kinetic_energy,mean_kinetic_energy,max_speed"];
const metricsLogButton = document.createElement("button");
metricsLogButton.textContent = "Download metrics log";
metricsLogButton.addEventListener("click", () => {
    const file = new Blob([metricsLog.join("\n") + "\n"], { type: "text/plain" });
    const url = URL.createObjectURL(file);
    const download = document.createElement("a");
    download.href = url;
    download.download = "log.txt";
    download.click();
    setTimeout(() => URL.revokeObjectURL(url), 0);
});
document.querySelector("header").append(metricsLogButton);
const densityColoring = document.getElementById("density-coloring");
const fieldRendering = document.getElementById("field-rendering");
fieldRendering.checked = experiment.rendering.mode === "field";
fieldRendering.addEventListener("change", () => {
    experiment.rendering.mode = fieldRendering.checked ? "field" : "particles";
});
const sim = new Simulator(canvas, experiment);
const fieldRenderer = new FieldRenderer(canvas, experiment.rendering, experiment.h);

function initializeExperiment(){
    const { N, columns, spacing, mass, boundaryMargin, vortex } = experiment;
    if(!Number.isInteger(N) || N < 0 || !Number.isInteger(columns) || columns < 1){
        throw new RangeError("N must be a nonnegative integer and columns a positive integer.");
    }
    const positive = [spacing, mass, experiment.h, experiment.speedOfSound,
        experiment.timeStep, experiment.densityFloorFraction, vortex.sigma];
    if(positive.some(value => !Number.isFinite(value) || value <= 0) ||
        !experiment.gravity.every(Number.isFinite) ||
        !Number.isFinite(experiment.viscosity) || experiment.viscosity < 0 ||
        !Number.isFinite(vortex.angularSpeed) ||
        !Number.isFinite(experiment.sloshing.amplitude) ||
        !Number.isFinite(experiment.sloshing.frequency) || experiment.sloshing.frequency < 0 ||
        !Number.isFinite(boundaryMargin) || boundaryMargin < 0){
        throw new RangeError("Experiment parameters must be finite and within their valid ranges.");
    }
    const actualColumns = Math.min(columns, N);
    const rows = N === 0 ? 0 : Math.ceil(N / actualColumns);
    const blockWidth = Math.max(0, actualColumns - 1)*spacing;
    const blockHeight = Math.max(0, rows - 1)*spacing;
    if(canvas.width <= 2*boundaryMargin || canvas.height <= 2*boundaryMargin ||
        blockWidth > canvas.width - 2*boundaryMargin ||
        blockHeight > canvas.height - 2*boundaryMargin){
        throw new RangeError("The particle layout exceeds the canvas. Adjust N, columns, spacing, or canvas size.");
    }

    // Calibrate reference density from a regular lattice at the chosen spacing.
    let restDensity = 0;
    const reach = Math.ceil(experiment.h / spacing);
    for(let row = -reach; row <= reach; row++){
        for(let column = -reach; column <= reach; column++){
            restDensity += mass*sim.kernel(Math.hypot(column, row)*spacing, 2);
        }
    }

    const particles = [];
    const startY = (canvas.height - blockHeight)/2;
    //const startY = canvas.height - boundaryMargin - blockHeight;
    for(let index = 0; index < N; index++){
        const row = Math.floor(index / actualColumns);
        const column = index % actualColumns;
        const rowColumns = Math.min(actualColumns, N - row*actualColumns);
        const startX = (canvas.width - (rowColumns - 1)*spacing)/2;
        const x = startX + column*spacing;
        const y = startY + row*spacing;
        const dx = x - canvas.width/2;
        const dy = y - canvas.height/2;
        const envelope = Math.exp(-(dx*dx + dy*dy)/(2*vortex.sigma*vortex.sigma));
        const ux = -vortex.angularSpeed*dy*envelope;
        const uy = vortex.angularSpeed*dx*envelope;
        particles.push(new Particle(x, y, ux, uy, restDensity, mass));
    }
    sim.initSim(particles, restDensity);
}

initializeExperiment();

function updateGravity(time) {

    const oscillations = time < experiment.sloshing.duration 
                        ? experiment.sloshing.amplitude * Math.sin(2 * Math.PI * experiment.sloshing.frequency * time)
                        : 0 
    sim.g[0] = experiment.gravity[0] + oscillations;
    sim.g[1] = experiment.gravity[1];
}

let previousPointer = null;

function canvasPoint(event) {
    const bounds = canvas.getBoundingClientRect();
    const scaleX = bounds.width / canvas.offsetWidth;
    const scaleY = bounds.height / canvas.offsetHeight;

    return {
        x: (event.clientX - bounds.left - canvas.clientLeft * scaleX) *
            canvas.width / (canvas.clientWidth * scaleX),
        y: (event.clientY - bounds.top - canvas.clientTop * scaleY) *
            canvas.height / (canvas.clientHeight * scaleY)
    };
}

canvas.style.touchAction = "none";

canvas.addEventListener("pointerdown", event => {
    if (!event.isPrimary || event.button !== 0) return;

    previousPointer = {
        ...canvasPoint(event),
        id: event.pointerId
    };
    canvas.setPointerCapture(event.pointerId);
});

canvas.addEventListener("pointermove", event => {
    if (!previousPointer || event.pointerId !== previousPointer.id) return;

    const point = canvasPoint(event);
    const dx = point.x - previousPointer.x;
    const dy = point.y - previousPointer.y;
    const radius = experiment.stirring.radius;
    const strength = experiment.stirring.strength;

    sim.particles.forEach(particle => {
        const distance = Math.hypot(
            particle.x - point.x,
            particle.y - point.y
        );
        if (distance >= radius) return;

        const weight = 1 - distance / radius;
        particle.ux += dx * strength * weight;
        particle.uy += dy * strength * weight;
    });

    previousPointer = { ...point, id: event.pointerId };
});

function stopStirring(event) {
    if (previousPointer?.id === event.pointerId) {
        previousPointer = null;
    }
}

canvas.addEventListener("pointerup", stopStirring);
canvas.addEventListener("pointercancel", stopStirring);
canvas.addEventListener("lostpointercapture", stopStirring);

//sim.simulation(experiment.timeStep);
function draw(){
    
    context.clearRect(0, 0, canvas.width, canvas.height);
    if (experiment.rendering.mode === "field") {
        fieldRenderer.draw(sim, densityColoring.checked);
        return;
    }
    //sim.lattice.forEach(p => console.log(p.ux+","+p.uy));
    sim.particles.forEach(p => {
        const rawfraction = densityColoring.checked
            ? Math.min(Math.max(p.d / sim.restDensity / experiment.rendering.densityScale, 0), 1)
            : Math.min(Math.hypot(p.ux, p.uy) / experiment.rendering.speedScale, 1);
        const steepness = 8.0;
        const fraction = Math.min((Math.pow(rawfraction * 0.5, steepness) * 1.0 * 1.0),1);
        const hue = experiment.rendering.slowHue * (1 - rawfraction);
        context.fillStyle = `hsl(${hue}, ${experiment.rendering.saturation}%, ${experiment.rendering.lightness}%)`;
        context.beginPath();
        context.arc(p.x, p.y, experiment.rendering.radius, 0, Math.PI * 2);
        context.fill();
    });

}
let simulationTime = 0;
let nextMetricsLogTime = 1;

function recordKineticEnergyMetrics(){
    let ensembleKineticEnergy = 0;
    let maxSpeed = 0;
    for(const particle of sim.particles){
        const speedSquared = particle.ux*particle.ux + particle.uy*particle.uy;
        ensembleKineticEnergy += 0.5*particle.mass*speedSquared;
        maxSpeed = Math.max(maxSpeed, Math.sqrt(speedSquared));
    }
    const meanKineticEnergy = sim.particles.length === 0
        ? 0
        : ensembleKineticEnergy / sim.particles.length;
    metricsLog.push([
        simulationTime,
        ensembleKineticEnergy,
        meanKineticEnergy,
        maxSpeed
    ].join(","));
}

function loop(){
    updateGravity(simulationTime);
    sim.simulation(experiment.timeStep);
    simulationTime += experiment.timeStep;
    draw();
    if(simulationTime >= nextMetricsLogTime){
        recordKineticEnergyMetrics();
        nextMetricsLogTime += 1;
    }
    window.requestAnimationFrame(loop);
}

window.requestAnimationFrame(loop);
