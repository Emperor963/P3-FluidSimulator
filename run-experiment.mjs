import { appendFileSync, writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { performance } from "node:perf_hooks";
import { Particle, Simulator } from "./fluids.js";
import { experiment } from "./experiment-settings.js";

const runDirectory = dirname(fileURLToPath(import.meta.url));
const logPath = join(runDirectory, "logs.txt");
const velocityLogPath = join(runDirectory, "velocity_snapshots.csv");
const trialCount = Number(process.argv[2] ?? 1);
const trialDurationSeconds = 60;
const sampleIntervalSeconds = 1;
const velocitySnapshotIntervalSeconds = trialDurationSeconds/4;

if (!Number.isInteger(trialCount) || trialCount < 1) {
    throw new RangeError("Pass a positive integer trial count, for example: node run-experiment.mjs 3");
}

const columns = [
    "trial", "real_time_seconds", "simulation_time",
    "ensemble_kinetic_energy", "mean_kinetic_energy", "average_rms_speed", "max_speed",
    "mean_velocity_x", "mean_velocity_y", "mean_local_density", "local_density_variance",
    "mean_pressure", "pressure_variance", "total_momentum_x", "total_momentum_y",
    "total_angular_momentum_about_canvas_center"
];
writeFileSync(logPath, `${columns.join(",")}\n`, "utf8");
writeFileSync(velocityLogPath,
    "trial,snapshot_seconds,real_time_seconds,simulation_time,particle_id,x,y,velocity_x,velocity_y\n",
    "utf8");

function initializeTrial(){
    const canvas = { width: experiment.canvas.width, height: experiment.canvas.height };
    const sim = new Simulator(canvas, experiment);
    const { N, columns: requestedColumns, spacing, mass, boundaryMargin, vortex } = experiment;
    const actualColumns = Math.min(requestedColumns, N);
    const rows = N === 0 ? 0 : Math.ceil(N / actualColumns);
    const blockWidth = Math.max(0, actualColumns - 1) * spacing;
    const blockHeight = Math.max(0, rows - 1) * spacing;
    if (!Number.isInteger(N) || N < 0 || !Number.isInteger(requestedColumns) || requestedColumns < 1 ||
        canvas.width <= 2 * boundaryMargin || canvas.height <= 2 * boundaryMargin ||
        blockWidth > canvas.width - 2 * boundaryMargin || blockHeight > canvas.height - 2 * boundaryMargin) {
        throw new RangeError("Experiment particle layout is invalid for the configured canvas.");
    }

    let restDensity = 0;
    const reach = Math.ceil(experiment.h / spacing);
    for (let row = -reach; row <= reach; row++) {
        for (let column = -reach; column <= reach; column++) {
            restDensity += mass * sim.kernel(Math.hypot(column, row) * spacing, 2);
        }
    }

    const particles = [];
    const startY = (canvas.height - blockHeight) / 2;
    for (let index = 0; index < N; index++) {
        const row = Math.floor(index / actualColumns);
        const column = index % actualColumns;
        const rowColumns = Math.min(actualColumns, N - row * actualColumns);
        const startX = (canvas.width - (rowColumns - 1) * spacing) / 2;
        const x = startX + column * spacing;
        const y = startY + row * spacing;
        const dx = x - canvas.width / 2;
        const dy = y - canvas.height / 2;
        const envelope = Math.exp(-(dx * dx + dy * dy) / (2 * vortex.sigma * vortex.sigma));
        const ux = -vortex.angularSpeed * dy * envelope;
        const uy = vortex.angularSpeed * dx * envelope;
        particles.push(new Particle(x, y, ux, uy, restDensity, mass));
    }
    sim.initSim(particles, restDensity);
    return sim;
}

function updateGravity(sim, simulationTime){
    const oscillations = simulationTime < experiment.sloshing.duration
        ? experiment.sloshing.amplitude * Math.sin(2 * Math.PI * experiment.sloshing.frequency * simulationTime)
        : 0;
    sim.g[0] = experiment.gravity[0] + oscillations;
    sim.g[1] = experiment.gravity[1];
}

function measure(sim, trial, elapsedSeconds, simulationTime){
    const particles = sim.particles;
    const count = particles.length;
    let ensembleKineticEnergy = 0;
    let speedSquaredSum = 0;
    let maxSpeed = 0;
    let velocityXSum = 0;
    let velocityYSum = 0;
    let densitySum = 0;
    let pressureSum = 0;
    let momentumX = 0;
    let momentumY = 0;
    let angularMomentum = 0;
    const pressures = new Array(count);
    const densities = new Array(count);

    for (let index = 0; index < count; index++) {
        const particle = particles[index];
        const speedSquared = particle.ux * particle.ux + particle.uy * particle.uy;
        const speed = Math.sqrt(speedSquared);
        const pressure = sim.c * sim.c * Math.max(0, particle.d - sim.restDensity);
        ensembleKineticEnergy += 0.5 * particle.mass * speedSquared;
        speedSquaredSum += speedSquared;
        maxSpeed = Math.max(maxSpeed, speed);
        velocityXSum += particle.ux;
        velocityYSum += particle.uy;
        densitySum += particle.d;
        pressureSum += pressure;
        pressures[index] = pressure;
        densities[index] = particle.d;
        momentumX += particle.mass * particle.ux;
        momentumY += particle.mass * particle.uy;
        angularMomentum += particle.mass * (
            (particle.x - experiment.canvas.width / 2) * particle.uy -
            (particle.y - experiment.canvas.height / 2) * particle.ux
        );
    }

    const meanDensity = count ? densitySum / count : 0;
    const meanPressure = count ? pressureSum / count : 0;
    let densitySquaredDeviationSum = 0;
    let pressureSquaredDeviationSum = 0;
    for (let index = 0; index < count; index++) {
        densitySquaredDeviationSum += (densities[index] - meanDensity) ** 2;
        pressureSquaredDeviationSum += (pressures[index] - meanPressure) ** 2;
    }
    const meanKineticEnergy = count ? ensembleKineticEnergy / count : 0;
    const averageRmsSpeed = count ? Math.sqrt(speedSquaredSum / count) : 0;
    const row = [
        trial, elapsedSeconds.toFixed(3), simulationTime,
        ensembleKineticEnergy, meanKineticEnergy, averageRmsSpeed, maxSpeed,
        count ? velocityXSum / count : 0, count ? velocityYSum / count : 0,
        meanDensity, count ? densitySquaredDeviationSum / count : 0,
        meanPressure, count ? pressureSquaredDeviationSum / count : 0,
        momentumX, momentumY, angularMomentum
    ];
    appendFileSync(logPath, `${row.join(",")}\n`, "utf8");
}

function recordVelocitySnapshot(sim, trial, snapshotSeconds, elapsedSeconds, simulationTime){
    const rows = sim.particles.map((particle, particleId) => [
        trial, snapshotSeconds, elapsedSeconds.toFixed(3), simulationTime, particleId,
        particle.x, particle.y, particle.ux, particle.uy
    ].join(","));
    appendFileSync(velocityLogPath, `${rows.join("\n")}\n`, "utf8");
}

for (let trial = 1; trial <= trialCount; trial++) {
    const sim = initializeTrial();
    let simulationTime = 0;
    const trialStart = performance.now();
    let nextSample = 0;
    let nextVelocitySnapshot = velocitySnapshotIntervalSeconds;
    console.log(`Trial ${trial}/${trialCount} started; logging to ${logPath}`);

    while ((performance.now() - trialStart) / 1000 < trialDurationSeconds) {
        updateGravity(sim, simulationTime);
        sim.simulation(experiment.timeStep);
        simulationTime += experiment.timeStep;

        const elapsedSeconds = (performance.now() - trialStart) / 1000;
        if (elapsedSeconds >= nextSample && elapsedSeconds < trialDurationSeconds) {
            measure(sim, trial, elapsedSeconds, simulationTime);
            nextSample += sampleIntervalSeconds;
        }
        while (nextVelocitySnapshot < trialDurationSeconds && elapsedSeconds >= nextVelocitySnapshot) {
            recordVelocitySnapshot(sim, trial, nextVelocitySnapshot, elapsedSeconds, simulationTime);
            nextVelocitySnapshot += velocitySnapshotIntervalSeconds;
        }
    }

    const finalElapsedSeconds = (performance.now() - trialStart) / 1000;
    measure(sim, trial, finalElapsedSeconds, simulationTime);
    recordVelocitySnapshot(sim, trial, trialDurationSeconds, finalElapsedSeconds, simulationTime);
    console.log(`Trial ${trial}/${trialCount} finished after 60 real seconds.`);
}

console.log(`All ${trialCount} trial(s) finished. Metrics saved in ${logPath}`);
