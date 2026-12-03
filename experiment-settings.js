// Shared settings for the browser and headless experiment entry points.
export const experiment = {
    N: 9000,
    columns: 125,
    spacing: 8, //dont exceed 10
    h: 20, //don't exceed 30
    mass: 0.2,
    gravity: [0, 0.0], //don't exceed 0.05
    speedOfSound: 20, //don't exceed 30
    viscosity: 10, //don't exceed 0.5
    timeStep: 0.1,
    densityFloorFraction: 0.01, //don't exceed 0.1
    boundaryMargin: 10,
    canvas: { width: 1012, height: 588 },
    vortex: { sigma: 100, angularSpeed: 0.00 }, //sigma don't exceed 130, angular speed lies in [-3.3/sigma, 3.3/sigma]
    sloshing: { amplitude: 0.1, frequency: 0.3, duration: 1}, //amplitude max (0.035 full box, 0.1 shallow), frequency don't exceed 0.5
    stirring: { radius: 80, strength: 0.3 },
    rendering: { mode: "field", fieldSpacing: 2, opacityDensity: 0.35, densityScale: 5, radius: 10, speedScale: 5, slowHue: 210, saturation: 90, lightness: 60 },
};