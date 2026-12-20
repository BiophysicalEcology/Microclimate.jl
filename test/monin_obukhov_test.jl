using Microclimate
using Microclimate: calc_obukhov_length, monin_obukhov_iteration, ObukhovLength, InverseObukhovLength, stability_parameter_at_height,
    momentum_stability_correction, heat_stability_correction, heat_gradient_stability_factor, calc_air_volumetric_heat_capacity, atmospheric_surface_profile!, allocate_profile, dry_air_properties,
    bulk_richardson_stability_parameter
using Unitful
using Test

include("helpers.jl")

bl = MoninObukhov()
z0 = 0.01u"m"
z = 10.0u"m"
atmospheric_pressure = 101325.0u"Pa"

function iteration_arguments(dT)  # dT = reference_temp - surface_temp
    reference_temp = 293.15u"K"
    surface_temp = reference_temp - dT
    ΔT = reference_temp - surface_temp
    mean_temp = (reference_temp + surface_temp) / 2
    air_volumetric_heat_capacity = calc_air_volumetric_heat_capacity(mean_temp)
    kinematic_viscosity = dry_air_properties(mean_temp, atmospheric_pressure).kinematic_viscosity
    return (reference_temp, surface_temp, 2.0u"m/s", z0, z, ΔT, air_volumetric_heat_capacity, kinematic_viscosity)
end

obukhov(dT) = calc_obukhov_length(bl, iteration_arguments(dT)...; initial_obukhov_length=-0.3u"m")
inverse_obukhov(dT) = monin_obukhov_iteration(bl, InverseObukhovLength(), iteration_arguments(dT)...;
    initial_value=inv(-0.3u"m"))

# Stability parameter at the reference height for an Obukhov length
stability_parameter_for(obukhov_length) = stability_parameter_at_height(ObukhovLength(), z, obukhov_length)

@testset "calc_obukhov_length: sign and continuity across the stable/unstable transition" begin
    unstable = obukhov(-2.0u"K")  # surface warmer than reference
    neutral = obukhov(0.0u"K")
    stable = obukhov(2.0u"K")     # surface cooler than reference
    @test ustrip(u"m", unstable.obukhov_length) < 0
    @test isapprox(stability_parameter_for(neutral.obukhov_length), 0.0; atol = 0.01)
    @test ustrip(u"m", stable.obukhov_length) > 0
    @test unstable.convective_heat_flux < 0.0u"W/m^2"
    @test stable.convective_heat_flux > 0.0u"W/m^2"

    # L should vary smoothly (no jump/oscillation) as dT sweeps the crossover.
    dTs = -3.0u"K":0.25u"K":3.0u"K"
    Ls = ustrip.(u"m", [obukhov(dT).obukhov_length for dT in dTs])
    @test all(isfinite, Ls[Ls .!= Inf .&& Ls .!= -Inf])  # no NaN anywhere
    # sign(L) matches sign(dT) throughout (dT>0 => surface cooler => stable => L>0)
    @test all(zip(dTs, Ls)) do (dT, L)
        ustrip(u"K", dT) == 0.0 || sign(L) == sign(ustrip(u"K", dT))
    end
end

@testset "bulk Stanton number stays positive in very stable air" begin
    for stability in (0.5, 5.0, 20.0, 100.0)
        heat_correction = heat_stability_correction(bl, stability)
        @test Microclimate._bulk_stanton(bl, log(z / z0), heat_correction, stability, z0, z) > 0
    end
end

@testset "inverse Obukhov length iteration matches the Obukhov length iteration" begin
    for dT in (-3.0u"K", -1.0u"K", -0.25u"K", 0.25u"K", 1.0u"K", 3.0u"K")
        direct = obukhov(dT)
        inverse = inverse_obukhov(dT)
        @test isapprox(stability_parameter_for(direct.obukhov_length), stability_parameter_at_height(InverseObukhovLength(), z, inverse.value); atol = 0.05)
        @test isapprox(direct.friction_velocity, inverse.friction_velocity; rtol = 0.01)
        @test isapprox(direct.convective_heat_flux, inverse.convective_heat_flux; rtol = 0.01, atol = 0.1u"W/m^2")
    end
    # Neutral: finite, and the stability parameter converges to zero
    @test isapprox(stability_parameter_at_height(InverseObukhovLength(), z, inverse_obukhov(0.0u"K").value), 0.0; atol = 0.01)
end

stability_pairs = (
    MoninObukhov(),
    MoninObukhov(; stable_stability=BeljaarsHoltslag()),
    MoninObukhov(; stable_stability=BusingerLinear()),
    MoninObukhov(; unstable_stability=NicheMapRUnstable(), stable_stability=NicheMapRStable()),
)
pair_name(model) = "$(nameof(typeof(model.unstable_stability)))/$(nameof(typeof(model.stable_stability)))"

@testset "$(pair_name(model)) stability corrections: type-stable, zero-allocation and continuous at neutral" for model in stability_pairs
    for L in (-5.0u"m", 5.0u"m", Inf * u"m")
        @inferred momentum_stability_correction(model, stability_parameter_for(L))
        @inferred heat_stability_correction(model, stability_parameter_for(L))
        @inferred heat_gradient_stability_factor(model, stability_parameter_for(L))
        @test allocations(momentum_stability_correction, model, stability_parameter_for(L)) == 0
        @test allocations(heat_stability_correction, model, stability_parameter_for(L)) == 0
        @test allocations(heat_gradient_stability_factor, model, stability_parameter_for(L)) == 0
    end
    # Φ_h = 1 at neutral; stable Φ_h > 1 (suppressed mixing), unstable Φ_h < 1 (enhanced).
    @test heat_gradient_stability_factor(model, stability_parameter_for(Inf * u"m")) == 1.0
    @test heat_gradient_stability_factor(model, stability_parameter_for(5.0u"m")) > 1.0
    @test heat_gradient_stability_factor(model, stability_parameter_for(-5.0u"m")) < 1.0
    # Both sides meet at neutral
    for ψ in (momentum_stability_correction, heat_stability_correction)
        @test abs(ψ(model, -1e-9)) < 1e-7 && abs(ψ(model, 1e-9)) < 1e-7
    end
    @test heat_gradient_stability_factor(model, -1e-9) ≈ heat_gradient_stability_factor(model, 1e-9) atol = 1e-7
end

@testset "$(pair_name(model)): Φ_h stays bounded in strongly stable air, keeping RaupachLTheoryAirProfile's T_L bounded" for model in
        (MoninObukhov(), MoninObukhov(; unstable_stability=NicheMapRUnstable(), stable_stability=NicheMapRStable()))
    for L in (10.0u"m", 1.0u"m", 0.1u"m", 0.01u"m", 0.0001u"m")
        @test 1.0 <= heat_gradient_stability_factor(model, stability_parameter_for(L)) <= 10.0
    end
end

@testset "$(pair_name(model)) bulk_richardson_stability_parameter inverts the bulk Richardson number" for model in stability_pairs
    height = 0.5u"m"
    roughness_length = 0.01u"m"
    neutral_log = log(height / roughness_length)
    bulk_richardson(ζ) = ζ * (neutral_log - heat_stability_correction(model, ζ) + heat_stability_correction(model, ζ * roughness_length / height)) /
        (neutral_log - momentum_stability_correction(model, ζ) + momentum_stability_correction(model, ζ * roughness_length / height))^2
    for richardson_number in (-2.0, -0.3, -0.01, 0.01, 0.1)
        ζ = bulk_richardson_stability_parameter(model, richardson_number, height, roughness_length)
        @test bulk_richardson(ζ) ≈ richardson_number rtol = 1e-6
    end
    # Near neutral ζ ≈ Ri·ln(z/z₀), not the gradient relation's ζ ≈ Ri
    @test bulk_richardson_stability_parameter(model, 1e-4, height, roughness_length) ≈ 1e-4 * neutral_log rtol = 1e-2
end

@testset "$(nameof(typeof(f))): Φ_h is the heat gradient of ψ_h, 1 - ζ dψ_h/dζ" for f in
        (ChengBrutsaert(), BeljaarsHoltslag(), BusingerLinear(), PaulsonDyer())
    for magnitude in (0.01, 0.5, 2.0, 20.0)
        stability_parameter = f isa PaulsonDyer ? -magnitude : magnitude
        h = 1e-6
        slope = (heat_stability_correction(f, stability_parameter + h) - heat_stability_correction(f, stability_parameter - h)) / 2h
        @test heat_gradient_stability_factor(f, stability_parameter) ≈ 1 - stability_parameter * slope rtol = 1e-6
    end
end

@testset "$(nameof(typeof(f))): smooth and strictly decreasing through the stable range" for f in (ChengBrutsaert(), BeljaarsHoltslag())
    stability_parameters = range(0.1, 50.0; length=2001)
    for ψ in (momentum_stability_correction, heat_stability_correction)
        values = ψ.(Ref(f), stability_parameters)
        @test all(<(0), diff(values))
        # No kinks: the slope changes gradually everywhere (NicheMapRStable's clamp jumps it by ~6)
        slopes = diff(values) ./ step(stability_parameters)
        @test maximum(abs, diff(slopes)) < 0.5
    end
end

@testset "$(pair_name(bl)) atmospheric_surface_profile!: no crash, sensible output across regimes" for bl in stability_pairs
    heights = [0.5, 1.0, 2.0, 5.0, 10.0]u"m"
    buffers = allocate_profile(bl, heights)
    for (reference_temperature, zenith_angle) in (
        (300.0u"K", 30.0u"°"),   # warm reference, daytime
        (280.0u"K", 30.0u"°"),   # cold reference, daytime
        (280.0u"K", 170.0u"°"),  # night, surface colder than reference (typical stable night)
        (300.0u"K", 170.0u"°"),  # night, surface *warmer* than reference (atypical, e.g. warm advection)
    )
        environment_instant = (; atmospheric_pressure=101325.0u"Pa", reference_temperature,
            reference_wind_speed=2.0u"m/s", reference_humidity=0.6, zenith_angle)
        result = atmospheric_surface_profile!(bl, buffers; roughness_length=0.01u"m", environment_instant, surface_temperature=290.0u"K")
        @test all(isfinite, ustrip.(u"K", result.air_temperature))
        @test all(isfinite, ustrip.(u"m/s", result.wind_speed))
        @test all(t -> 0.0 <= t <= 1.0, result.relative_humidity)
        @test all(>=(0.0u"m/s"), result.wind_speed)
    end
end

@testset "MomentumCorrectionLimit bounds the stability where the momentum correction reaches its fraction of the log term" begin
    limit = MomentumCorrectionLimit()
    limits = Microclimate.inverse_obukhov_length_limits(limit, bl, z, z0)
    correction(inverse_length) = momentum_stability_correction(bl, z0 * inverse_length) - momentum_stability_correction(bl, z * inverse_length)
    @test limits.unstable < 0.0u"m^-1" < limits.stable
    @test isfinite(limits.unstable) && isfinite(limits.stable)
    @test correction(limits.stable) ≈ limit.fraction * log(z / z0) rtol = 1e-6
    @test -correction(limits.unstable) ≈ limit.fraction * log(z / z0) rtol = 1e-6
    for inverse_length in (-10.0, -0.01, 0.01, 10.0) .* u"m^-1"
        limited = Microclimate.limit_inverse_obukhov_length(inverse_length, limits)
        @test limits.unstable <= limited <= limits.stable
        @test sign(limited) == sign(inverse_length)
    end
    unlimited = Microclimate.inverse_obukhov_length_limits(NoStabilityLimit(), bl, z, z0)
    @test Microclimate.limit_inverse_obukhov_length(10.0u"m^-1", unlimited) == 10.0u"m^-1"
end

@testset "atmospheric_surface_profile!: calm air keeps the log-law wind profile" begin
    heights = [0.5, 10.0]u"m"
    buffers = allocate_profile(bl, heights)
    environment_instant = (; atmospheric_pressure=101325.0u"Pa", reference_temperature=293.0u"K",
        reference_wind_speed=0.2u"m/s", reference_humidity=0.6, zenith_angle=30.0u"°")
    result = atmospheric_surface_profile!(bl, buffers; roughness_length=0.01u"m", environment_instant, surface_temperature=293.0u"K")
    @test result.friction_velocity ≈ bl.min_friction_velocity rtol = 1e-6  # smooth floor
    # The iteration stops within its tolerance of neutral, 0.01 in z/L
    @test result.wind_speed[1] ≈ 0.2u"m/s" * log(0.5 / 0.01) / log(10.0 / 0.01) rtol = 1e-2
end

@testset "IteratedSurfaceStability: stable air damps the ground's heat transfer" begin
    neutral_model = MoninObukhov(; min_friction_velocity = 0.01u"m/s")
    iterated_model = MoninObukhov(; surface_stability = IteratedSurfaceStability(), min_friction_velocity = 0.01u"m/s")
    fluxes(model, surface_temperature, zenith_angle; wind_speed = 2.0u"m/s") = Microclimate.surface_fluxes(model;
        surface_temperature, air_temperature = 273.15u"K", wind_speed, zenith_angle, roughness_length = 0.003u"m",
        reference_height = 2.0u"m", atmospheric_pressure)
    night = 120.0u"°"
    # Neutral at ΔT = 0, damped below neutral when the surface is cooler, more so as it cools
    neutral = fluxes(neutral_model, 273.15u"K", night).heat_transfer_coefficient
    @test fluxes(iterated_model, 273.15u"K", night).heat_transfer_coefficient ≈ neutral rtol = 1e-2  # iteration tolerance
    coefficients = [fluxes(iterated_model, 273.15u"K" - dT, night).heat_transfer_coefficient for dT in [0.5, 2.0, 5.0]u"K"]
    @test all(<(neutral), coefficients)
    @test issorted(coefficients; rev = true)
    @test all(>(0.0u"W/m^2/K"), coefficients)
    # Continuous across ΔT = 0 and through sunset
    h(dT, zenith_angle) = ustrip(u"W/m^2/K", fluxes(iterated_model, 273.15u"K" - dT, zenith_angle).heat_transfer_coefficient)
    @test h(1e-6u"K", night) ≈ h(-1e-6u"K", night) rtol = 1e-4
    @test h(-2.0u"K", 89.9u"°") ≈ h(-2.0u"K", 90.1u"°") rtol = 1e-10
    # Unstable daytime fluxes as the default's
    @test fluxes(iterated_model, 280.0u"K", 40.0u"°").heat_transfer_coefficient ≈
        fluxes(neutral_model, 280.0u"K", 40.0u"°").heat_transfer_coefficient rtol = 1e-6
    # Calm stable air: finite and positive
    calm = fluxes(iterated_model, 263.15u"K", night; wind_speed = 0.1u"m/s")
    @test isfinite(ustrip(calm.heat_transfer_coefficient)) && calm.heat_transfer_coefficient > 0.0u"W/m^2/K"
end
