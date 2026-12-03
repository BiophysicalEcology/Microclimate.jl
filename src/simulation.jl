# Output quantities are written straight into the result buffers; any other
# quantity in `forcings` (e.g. vapour pressure feeding a derived humidity) is an
# intermediate and needs a scratch buffer. Allocate one per intermediate.
allocate_interpolation_scratch(::Nothing, output) = nothing
function allocate_interpolation_scratch(env, output)
    fs = env.forcings
    names = filter(name -> !hasproperty(output, name), keys(fs))
    return NamedTuple{names}(map(k -> _quantity_buffer(getproperty(fs, k)), names))
end

_quantity_buffer(f::DielForcing) = zeros(eltype(first(f.values)), 24 * n_days(f))

function populate_weather!(output, mp, solar_radiation_out, interpolation_scratch)
    (; hours) = mp.model
    days = mp.days
    shortwave_model = mp.model.atmosphere.radiation.shortwave_model
    (; environment_minmax, environment_daily, environment_hourly) = mp.inputs
    interpolate_minmax!(output, environment_minmax, environment_daily, environment_hourly, solar_radiation_out, interpolation_scratch)
    (; global_radiation, diffuse_fraction) = adjust_for_cloud_cover!(
        output, solar_radiation_out, days, hours, shortwave_model,
    )
    output.diffuse_fraction .= diffuse_fraction
    if !isnothing(environment_hourly) && !isnothing(environment_hourly.global_radiation)
        # Measured shortwave with the sun below the horizon (a pyranometer's night offset or a
        # gap fill) is dropped, so the canopy and the ground see the same sky
        output.global_radiation .= ifelse.(solar_radiation_out.zenith_angle .>= 90u"°",
            0.0u"W/m^2", environment_hourly.global_radiation)
    else
        output.global_radiation .= global_radiation
    end
    return output
end

# Apply snow surface overrides (albedo, wetness, emissivity) and compute the
# longwave sky terms in one place. Returns concrete Float64 / NamedTuple types
# regardless of whether snow is active so that consumers (in particular the
# integrator's `p` field) see stable types.
#
# PR #102 / Fortran OSUB.f:354 (`IF IFINAL .LT. ND GO TO 200`) skips the snow
# block on non-final spinup iters — overrides are applied only on the final
# (output) iter. We mirror that via the `is_last_iter` flag.
@inline function apply_snow_overrides(::NoSnow, snow_state, snow_scratch, step, site, moisture_mode, soil_wetness, environment_instant, longwave_model, vapour_pressure_equation; is_last_iter::Bool=true)
    longwave_sky = precompute_longwave_sky(longwave_model;
        site, environment_instant, vapour_pressure_equation)
    return (;
        albedo = environment_instant.albedo,
        surface_emissivity = environment_instant.surface_emissivity,
        effective_wetness = get_soil_wetness(moisture_mode, environment_instant, soil_wetness),
        longwave_sky,
    )
end

@inline function apply_snow_overrides(snow_model::SnowModel, snow_state, snow_scratch, step,
    site, moisture_mode, soil_wetness, environment_instant, longwave_model, vapour_pressure_equation;
    is_last_iter::Bool=true,
)
    # Fortran OSUB.f line 1023-1041: snow surface overrides fire only when the
    # previous hour had snow on the ground (prev_depth > 0). Additionally, on
    # spinup iters (IFINAL < ND) snow code is skipped entirely.
    snow_active = is_last_iter && (
        (step > 1 ? snow_scratch.snow_depth_hourly[step - 1] : snow_state.current_depth) > 0.0u"cm"
    )
    if snow_active
        albedo = snow_albedo(snow_state.days_since_snow)
        surface_emissivity = SNOW_EMISSIVITY
        effective_wetness = 1.0
    else
        albedo = environment_instant.albedo
        surface_emissivity = environment_instant.surface_emissivity
        effective_wetness = get_soil_wetness(moisture_mode, environment_instant, soil_wetness)
    end
    longwave_sky = precompute_longwave_sky(longwave_model;
        site, environment_instant, vapour_pressure_equation, surface_emissivity)
    return (; albedo, surface_emissivity, effective_wetness, longwave_sky)
end

# The hour's Ground: the soil surface's properties and the litter on it
hour_ground(litter_model; albedo, emissivity, longwave_absorption, effective_wetness, snow_present,
    litter_water_content=initial_litter_water_content(litter_model)) =
    Ground(; soil_albedo=albedo, soil_emissivity=emissivity, soil_longwave_absorption=longwave_absorption, soil_wetness=effective_wetness,
        litter=litter_model, litter_water_content, snow_covered=snow_present)

# The ground boundary the soil takes from the canopy: the direct and diffuse fractions of the
# global shortwave and the longwave reaching the ground, and the canopy's GroundAirExchange
function canopy_ground_boundary(ground_shortwave, ground_downward_longwave, ground_air;
    direct_horizontal_irradiance, diffuse_horizontal_irradiance,
)
    global_horizontal_irradiance = direct_horizontal_irradiance + diffuse_horizontal_irradiance
    ground_shortwave_transmission = if global_horizontal_irradiance > 0.0u"W/m^2"
        (; direct = ground_shortwave.ground_direct_shortwave / global_horizontal_irradiance,
           diffuse = ground_shortwave.ground_diffuse_shortwave / global_horizontal_irradiance)
    else
        (; direct = 0.0, diffuse = 0.0)
    end
    return (;
        ground_shortwave_transmission,
        ground_downward_longwave,
        ground_air,
    )
end

# Solves the canopy for the hour, and returns what the soil needs from it, the updated
# canopy_source_temperature and (for diagnostics) the full canopy result.
# NoCanopy passes everything through unchanged/nothing.
function apply_canopy_overrides(::NoCanopy, buffers, soil_hour!;
    boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant, ground,
    ground_temperature, canopy_source_temperature, rainfall, direct_horizontal_irradiance, diffuse_horizontal_irradiance,
    leaf_water_potential,
)
    return (;
        ground_shortwave_transmission = nothing,
        ground_downward_longwave = nothing,
        canopy_source_temperature,
        canopy_result = nothing,
        ground_air = nothing,
    )
end

function apply_canopy_overrides(model::MultilayerCanopy, buffers, soil_hour!::S;
    boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant, ground,
    ground_temperature, canopy_source_temperature, rainfall, direct_horizontal_irradiance, diffuse_horizontal_irradiance,
    leaf_water_potential,
) where S
    canopy_inputs = CanopyEnergyBalanceInputs(model;
        environment_instant, zenith_angle = environment_instant.zenith_angle,
        direct_horizontal_irradiance, diffuse_horizontal_irradiance, ground, ground_temperature,
        canopy_source_temperature, rainfall, leaf_water_potential,
    )
    boundary(ground_shortwave, ground_downward_longwave, ground_air) = canopy_ground_boundary(ground_shortwave,
        ground_downward_longwave, ground_air; direct_horizontal_irradiance, diffuse_horizontal_irradiance)
    canopy_result = canopy_energy_balance!(buffers, model, boundary_layer_model, canopy_inputs;
        site, vapour_pressure_equation, soil_hydraulic_model,
        ground_temperature_after_hour=(_, ground_shortwave, ground_downward_longwave, ground_air) ->
            soil_hour!(model.convergence_model.ground_temperature_model,
                boundary(ground_shortwave, ground_downward_longwave, ground_air)))
    return (; boundary(canopy_result, canopy_result.ground_downward_longwave, canopy_result.ground_air)...,
        canopy_source_temperature = buffers.leaf.leaf_temperature[1], canopy_result)
end

function sync_inactive_snow_temps(snow_temperatures::SVector{N}, snow_scratch) where N
    sync = snow_temperatures[1]
    return SVector(ntuple(N) do k
        snow_scratch.node_depths[k] > 0.0u"cm" ? snow_temperatures[k] : sync
    end)
end

# Hoisted to avoid closure-capture of `t` when it's also reassigned inside
# `solve_soil!` (which would force Julia to box `t` for the whole function).
@inline _filled_svec(val, ::Val{N}) where N = SVector(ntuple(_ -> val, Val(N)))

# Sets snow nodes above the first active one (all of them if none) to `sync_temp`.
@inline _sync_snow_to_active(snow_temperatures::SVector{N,T}, ::Nothing, sync_temp) where {N,T} =
    _filled_svec(sync_temp, Val(N))
@inline _sync_snow_to_active(snow_temperatures::SVector{N,T}, first_active::Int, sync_temp) where {N,T} =
    SVector(ntuple(k -> k < first_active ? sync_temp : snow_temperatures[k], Val(N)))

# The solver state: snow temperatures, if any, then soil temperatures.
combine_ode_state(::Nothing, soil_temperatures, _) = soil_temperatures
combine_ode_state(snow_temperatures::SVector, soil_temperatures, _) = vcat(snow_temperatures, soil_temperatures)

# Mean of `arr[start:stop]` plus one repeat of the final element (Fortran
# SINEC's TINS uses 25 nodes — 24 hourly values + the last repeated). Avoids
# `[arr[r]; arr[r][1]]` concatenation which heap-allocates intermediate Vectors.
@inline function _tins_mean_K(arr, start::Int, stop::Int)
    n = stop - start + 1
    s = u"K"(arr[start])
    for i in (start+1):stop
        s += u"K"(arr[i])
    end
    s += u"K"(arr[stop])  # 25th sample = repeat of last hour
    return s / (n + 1)
end

# Dispatched split of the integrator state back into (snow_temperatures, T_soil). For
# NoSnow returns (nothing, T_result). For SnowModel{N_snow}, peels off the
# first N_snow entries as snow_temperatures and the rest as T_soil. All sizes are
# compile-time constants from snow_model and T_result's type parameters.
@inline split_ode_state(::NoSnow, T_result) = (nothing, T_result)
@inline function split_ode_state(::SnowModel{N_snow}, T_result::SVector{N_total,T}) where {N_snow, N_total, T}
    snow_temperatures = SVector(ntuple(k -> T_result[k], Val(N_snow)))
    T_soil = SVector(ntuple(k -> T_result[N_snow + k], Val(N_total - N_snow)))
    return snow_temperatures, T_soil
end

"""
    init(problem::MicroProblem) -> MicroCache

Allocate a [`MicroCache`](@ref) for `problem`: every buffer the solve loop
touches, sized for `problem.model`. Call [`solve!`](@ref) to run it, or
[`reinit!`](@ref) first to swap in different [`MicroInputs`](@ref) without
reallocating.
"""
function CommonSolve.init(mp::MicroProblem)
    model = mp.model
    (; hours, site, vapour_pressure_equation, config) = model
    (; depths) = model.soil
    soil_profile = model.soil.profile
    soil_properties_model = model.soil.properties_model
    soil_hydraulic_model = model.soil.hydraulic_model
    soil_energy_model = model.soil.energy_model
    (; heights, radiation, boundary_layer_model) = model.atmosphere
    snow_model = model.snow
    canopy_model = model.canopy
    days = mp.days
    longwave_model = radiation.longwave_model
    (; environment_minmax, environment_daily, environment_hourly,
       initial_soil_temperature, initial_soil_moisture,
       initial_snow_depth, initial_snow_temperature, initial_snow_density) = mp.inputs
    n_snow = n_snow_nodes(snow_model)
    ndays = length(days)
    nhours = length(hours)
    nsteps = ndays * nhours
    num_soil_nodes = length(depths)
    num_ode_nodes = n_snow + num_soil_nodes

    # Solar radiation: pre-allocate output and scratch buffers once, reuse on
    # each solve! via solar_radiation!.
    solar_radiation_out, solar_buffers = allocate_solar(mp)
    solve_solar!(solar_radiation_out, solar_buffers, mp)

    # Output arrays (always soil-node sized)
    output = MicroResult(nsteps, num_soil_nodes, length(heights), solar_radiation_out, n_snow, n_canopy_layers(canopy_model, heights))

    # Snow state and scratch
    snow_state = initial_snow_state(snow_model, initial_snow_depth, initial_snow_density)
    snow_scratch = allocate_snow_scratch(snow_model, nsteps, num_ode_nodes, depths)

    # Fill output weather arrays with placeholder values so the prototype ODE integrator
    # can be allocated without NaNs. Real values are set at the start of solve!.
    fill!(output.pressure, 101325.0u"Pa")
    fill!(output.reference_temperature, 293.0u"K")
    fill!(output.reference_wind_speed, 1.0u"m/s")
    fill!(output.reference_humidity, 0.5)
    fill!(output.cloud_cover, 0.0)
    fill!(output.global_radiation, 300.0u"W/m^2")

    # All up-front allocation lands in one MicroBuffers struct.
    buffers = MicroBuffers(
        solar_radiation_out,
        solar_buffers,
        allocate_profile(boundary_layer_model, heights),
        allocate_profile(boundary_layer_model, heights),
        allocate_soil_energy_balance(soil_energy_model, num_ode_nodes),
        allocate_soil_properties(zeros(num_soil_nodes), soil_properties_model, soil_profile),
        allocate_phase_transition(soil_energy_model.freezing_model, num_soil_nodes),
        allocate_soil_water_balance(soil_hydraulic_model, num_soil_nodes),
        snow_scratch,
        allocate_interpolation_scratch(environment_minmax, output),
        # The canopy checks its lowest layer is above the ground roughness on every day
        allocate_canopy(canopy_model, heights, boundary_layer_model; vapour_pressure_equation, soil_hydraulic_model,
            ground_roughness_length=maximum(environment_daily.ground_roughness_length)),
    )

    # ODE integrator — sized for the combined (snow + soil) vector
    soil_moisture = collect(initial_soil_moisture)
    ∑phase = zeros(typeof(1.0u"J"), num_soil_nodes)
    initial_soil_temperatures = if isnothing(initial_soil_temperature)
        SVector(ntuple(_ -> 280.0u"K", num_soil_nodes))
    else
        SVector(ntuple(i -> initial_soil_temperature[i], num_soil_nodes))
    end
    initial_snow_temperatures = init_snow_temperatures(snow_model, initial_snow_temperature)
    ode_state = combine_ode_state(initial_snow_temperatures, initial_soil_temperatures, n_snow)

    # Build prototype depths for ODE (combined snow + soil)
    if n_snow > 0
        depths_proto = collect(combined_depths(snow_model, snow_state, snow_scratch, depths))
    else
        depths_proto = collect(depths)
    end

    populate_weather!(output, mp, solar_radiation_out, buffers.interpolation)

    # Pre-allocate the day-forcing interpolations once. The 8 ScaledInterpolations
    # wrap 25-element coefficient buffers that get refilled per day-iter via
    # `update_forcing_day!` — no per-day construction.
    forcing = allocate_forcing(output, solar_radiation_out)
    update_forcing_day!(forcing, solar_radiation_out, output, 1)

    environment_day = get_day(environment_daily, 1)
    environment_instant = get_instant(environment_day, environment_hourly, output, soil_moisture, 1)
    longwave_sky = precompute_longwave_sky(longwave_model;
        site, environment_instant, vapour_pressure_equation)
    hourly_proto = HourlySoilEnergyInputs(;
        depths=depths_proto, environment_instant,
        ground=hour_ground(model.surface.litter_model;
            albedo=environment_instant.albedo, emissivity=environment_instant.surface_emissivity,
            longwave_absorption=longwave_model.ground_absorption, effective_wetness=0.0, snow_present=false),
        longwave_sky,
        snow_state=initial_snow_state(snow_model),
        initial_ground_overrides(canopy_model)...,
    )
    inputs_proto = SoilEnergyInputs(model, hourly_proto, forcing, buffers, soil_moisture)
    ode_integrator = allocate_ode_integrator(soil_energy_model, ode_state, inputs_proto)

    state = MicroState(soil_moisture, ∑phase, similar(∑phase))

    ground_temperature_solver = allocate_ground_temperature(canopy_model, ode_integrator, ode_state)

    return MicroCache(mp, output, state, buffers, forcing, ode_integrator, ground_temperature_solver, Val(num_soil_nodes))
end

"""
    solve!(cache::MicroCache) -> MicroResult

Run `cache.problem` in place, reusing `cache`'s pre-allocated buffers, and
return the [`MicroResult`](@ref) (also `cache.output`, updated in place).
Call [`reinit!`](@ref) first to solve different [`MicroInputs`](@ref) on the
same cache.
"""
function CommonSolve.solve!(cache::MicroCache)
    mp = cache.problem
    output = cache.output
    solar_radiation_out = cache.buffers.solar_out

    # Recompute solar in place into the pre-allocated cache buffers.
    solve_solar!(solar_radiation_out, cache.buffers.solar, mp)

    populate_weather!(output, mp, solar_radiation_out, cache.buffers.interpolation)
    # Solve soil temperature and moisture
    solve_soil!(cache)
    # Solve air temperatures, windspeed and humidity
    solve_air!(cache)

    return output
end

"""
    solve(problem::MicroProblem) -> MicroResult

Allocate and solve `problem` in one call (`solve!(init(problem))`). For
repeated runs on the same model with different inputs, call [`init`](@ref)
once and reuse the cache with [`reinit!`](@ref)/[`solve!`](@ref) instead.
"""
function CommonSolve.solve(mp::MicroProblem)
    return solve!(init(mp))
end

"""
    reinit!(cache::MicroCache, inputs::MicroInputs)
    reinit!(cache::MicroCache, model::MicroModel, inputs::MicroInputs)

Swap the inputs, and optionally the model, on `cache.problem` while keeping
every pre-allocated array. A new `model` must have the same types and
dimensions as the original, e.g. the same model with a different `site` or
soil `profile` (see `ConstructionBase.setproperties`). Invalid sizes surface
as a `BoundsError` or unit mismatch on first access during `solve!`.
"""
reinit!(cache::MicroCache, inputs::MicroInputs) = reinit!(cache, cache.problem.model, inputs)
function reinit!(cache::MicroCache, model::MicroModel, inputs::MicroInputs)
    (; days, time_mode) = cache.problem
    cache.problem = MicroProblem(days, time_mode, model, inputs)
    (; hourly, forcing, buffers, soil_moisture) = cache.ode_integrator.p
    cache.ode_integrator.p = SoilEnergyInputs(model, hourly, forcing, buffers, soil_moisture)
    return cache
end

function allocate_solar(mp::MicroProblem)
    (; hours) = mp.model
    days = mp.days
    solar_radiation_model = mp.model.atmosphere.radiation.solar_radiation_model
    nmax = solar_radiation_model.wavelength_count
    nsteps = length(days) * length(hours)
    out = SolarRadiation.allocate_output_arrays(nsteps, length(days), nmax)
    buffers = SolarRadiation.allocate_buffers(nmax, solar_radiation_model.diffuse_model)
    return out, buffers
end

# In-place recompute: writes solar values directly into pre-allocated arrays
function solve_solar!(out::NamedTuple, buffers::NamedTuple, mp::MicroProblem)
    (; hours) = mp.model
    days = mp.days
    solar_radiation_model = mp.model.atmosphere.radiation.solar_radiation_model
    site = mp.model.site
    # SolarRadiation takes one ground albedo for the whole run, for the terrain's reflected light, so it gets the mean daily albedo
    SolarRadiation.solar_radiation!(out, buffers, solar_radiation_model;
        days, hours, solar_terrain=SolarRadiation.SolarTerrain(site, mean(mp.inputs.environment_daily.albedo)),
    )
    # Cap zenith angles at 90° (sun-below-horizon sentinel). In-place broadcast
    # avoids the boolean-mask indexing path which allocates the mask vector.
    @. out.zenith_angle = min(out.zenith_angle, 90u"°")
    @. out.zenith_slope_angle = min(out.zenith_slope_angle, 90u"°")
    return out
end

function interpolate_minmax!(output, environment_minmax, environment_daily, environment_hourly, solar_radiation_out, interpolation_scratch)
    # Expand each forcing's diel curve to hourly, writing directly into the
    # matching output buffer.
    # Fill every quantity buffer: output quantities into the result, intermediates
    # into scratch. Derived quantities (e.g. humidity from vapour pressure) read
    # the forcings filled before them.
    buffers = merge(ConstructionBase.getproperties(output), interpolation_scratch)
    populate_quantities!(buffers, environment_minmax.forcings, solar_radiation_out, consecutive_days(environment_minmax))

    # Clamp humidity and cloud cover to [_, 1.0] without allocating a mask Vector.
    for i in eachindex(output.reference_humidity)
        if output.reference_humidity[i] > 1.0
            output.reference_humidity[i] = 1.0
        end
    end
    for i in eachindex(output.cloud_cover)
        if output.cloud_cover[i] > 1.0
            output.cloud_cover[i] = 1.0
        end
    end

    output.pressure .= environment_hourly.pressure
    return nothing
end
function interpolate_minmax!(output, environment_minmax::Nothing, environment_daily, environment_hourly, solar_radiation_out, _)
    output.cloud_cover .= environment_hourly.cloud_cover
    output.reference_temperature .= environment_hourly.reference_temperature
    output.pressure .= environment_hourly.pressure
    output.reference_wind_speed .= environment_hourly.reference_wind_speed
    output.reference_humidity .= environment_hourly.reference_humidity

    return 
end

function adjust_for_cloud_cover!(output, solar_radiation_out, days, hours,
    shortwave_model::AbstractShortwaveModel=AngstromMaxwellShortwave(),
)
    # `solar_radiation_out.day_of_year` is already a per-step Vector — reuse it
    # instead of `repeat(days, inner=length(hours))` which allocates.
    zenith_angle = solar_radiation_out.zenith_angle
    direct_horizontal = solar_radiation_out.direct_horizontal
    diffuse_horizontal = solar_radiation_out.diffuse_horizontal
    cloud = output.cloud_cover
    doy = solar_radiation_out.day_of_year
    return shortwave_radiation!(shortwave_model, output, cloud, diffuse_horizontal, direct_horizontal, zenith_angle, doy)
end

# Solves soil temperature and moisture using pre-allocated cache buffers
function solve_soil!(cache::MicroCache)
    mp = cache.problem
    model = mp.model
    (; hours, site, vapour_pressure_equation, config) = model
    (; depths) = model.soil
    soil_profile = model.soil.profile
    soil_properties_model = model.soil.properties_model
    soil_hydraulic_model = model.soil.hydraulic_model
    soil_energy_model = model.soil.energy_model
    moisture_mode = model.soil.moisture_strategy
    (; evaporation_model, condensation_model, max_surface_pool) = model.surface
    (; heights, radiation, boundary_layer_model) = model.atmosphere
    snow_model = model.snow
    canopy_model = model.canopy
    days = mp.days
    longwave_model = radiation.longwave_model
    soil_freezing_model = soil_energy_model.freezing_model
    (; environment_daily, environment_hourly,
       initial_soil_temperature, initial_soil_moisture,
       initial_snow_depth, initial_snow_temperature, initial_snow_density) = mp.inputs
    n_snow = n_snow_nodes(snow_model)
    soil_moisture = cache.state.soil_moisture
    ∑phase = cache.state.∑phase
    ∑phase_day_start = cache.state.∑phase_day_start
    output = cache.output
    buffers = cache.buffers
    solar_radiation_out = buffers.solar_out
    ode_integrator = cache.ode_integrator
    ground_temperature_solver = cache.ground_temperature_solver
    forcing = cache.forcing

    (; convergence, rainfall_schedule) = config
    time_mode = mp.time_mode
    (; campbell_b_parameter, air_entry_water_potential) = soil_profile.hydraulics

    ndays = length(days)
    nhours = length(hours)
    num_soil_nodes = length(depths)
    # Type-level soil-node count for `ntuple(f, Val(N))` constructions below.
    Nsoil = cache.num_soil_nodes_val

    # initial conditions — soil_temperatures is always SVector{N_soil}
    # Default fallback (initial_soil_temperature=nothing): uniform daily mean of the
    # first day's reference air temperature, matching Fortran SINEC.f's TINS computation
    # (TIN = mean of the 25-element TAIRRY array; SINEC.f:124-138).
    if isnothing(initial_soil_temperature)
        t_init = _tins_mean_K(output.reference_temperature, 1, nhours)
        soil_temperatures = _filled_svec(t_init, Nsoil)
    else
        if num_soil_nodes != length(initial_soil_temperature)
            error("Initial soil temperature must match length of 'depths'")
        end
        soil_temperatures = SVector(ntuple(i -> initial_soil_temperature[i], Nsoil))
    end

    # Snow temperature — concrete SVector{N_snow} for SnowModel, `nothing` for
    # NoSnow. Dispatching on `snow_model` type avoids the Union{Nothing,SVector}
    # that a runtime ternary would produce.
    snow_temperatures = init_snow_temperatures(snow_model, initial_snow_temperature)

    # Reset pre-allocated scratch arrays
    ∑phase .= 0.0u"J" # TODO decide whether this should happen and fix in Fortran
    soil_moisture .= initial_soil_moisture
    snow_state = initial_snow_state(snow_model, initial_snow_depth, initial_snow_density)
    reset_snow_scratch!(snow_model, buffers.snow)
    reset_canopy_scratch!(canopy_model, buffers.canopy)
    reset_canopy_starting_state!(canopy_model, buffers.canopy)
    buffers.condensation_profile.obukhov_length_prev[] = INITIAL_OBUKHOV_LENGTH
    buffers.air_profile.obukhov_length_prev[] = INITIAL_OBUKHOV_LENGTH
    buffers.soil_energy_balance.obukhov_length_prev[] = INITIAL_OBUKHOV_LENGTH
    ode_integrator.dt = first_soil_step(mp.model.soil.energy_model)
    SciMLBase.set_proposed_dt!(ode_integrator, ode_integrator.dt)

    update_soil_properties!(output, buffers.soil_properties, soil_properties_model;
        soil_temperature=soil_temperatures, soil_moisture, soil_profile,
        atmospheric_pressure=101325.0u"Pa", step=1
    )

    # Write soil saturation moisture and initial soil water potential without
    # allocating intermediate broadcast Vectors. `saturation_water_content` is
    # the existing scratch buffer used by `soil_water_balance!`; its first
    # `num_soil_nodes` entries hold the same per-depth value (the +1 entry is
    # the deep boundary, set elsewhere).
    soil_saturation_moisture = buffers.soil_water_balance.saturation_water_content
    for i in eachindex(soil_moisture)
        soil_saturation_moisture[i] = 1.0 - soil_profile.bulk_density[i] / soil_profile.mineral_density[i]
        output.soil_water_potential[1, i] =
            air_entry_water_potential[i] * (soil_saturation_moisture[i] / soil_moisture[i]) ^ campbell_b_parameter[i]
    end
    _write_row!(output.soil_temperature, 1, soil_temperatures)
    _write_row!(output.soil_moisture, 1, soil_moisture)
    _ground_heat_flux!(output, 1, depths)

    initialise_soil_humidity!(moisture_mode, output,
        view(output.soil_water_potential, 1, :), soil_temperatures)

    environment_day = get_day(environment_daily, 1)
    environment_instant = get_instant(environment_day, environment_hourly, output, soil_moisture, 1)
    longwave_sky = precompute_longwave_sky(longwave_model; site, environment_instant, vapour_pressure_equation)

    # simulate all days
    pool = 0.0u"kg/m^2" # TODO make this an initialisation option
    standing_dew = 0.0u"kg/m^2"    # standing (formed-minus-lost) dew on the ground, ⊆ pool
    standing_frost = 0.0u"kg/m^2"  # standing (formed-minus-lost) frost on the ground, ice, not in pool
    runoff = 0.0u"kg/m^2" # cumulative; water above max_surface_pool, never reset per-day
    litter_water_content = initial_litter_water_content(model.surface.litter_model) # water per dry mass in the litter
    soil_wetness = 0.0 # solved surface wetness, used by DynamicSoilMoisture
    Q_freeze = 0.0u"W/m^2"  # Fortran COMMON/melt/QFREZE: persists across hours
    infil_out = nothing
    canopy_source_temperature = soil_temperatures[1]  # lagged canopy-atmosphere coupling boundary; bootstrap at ground equilibrium
    leaf_water_potential = 0.0u"J/kg"  # lagged Campbell-solved value; bootstrap fully hydrated
    for j in 1:ndays
        iday = j
        environment_day = get_day(environment_daily, iday)
        update_forcing_day!(forcing, solar_radiation_out, output, iday)
        niter = iterations_for_day(time_mode, convergence, j)
        # Find solar midnight: noon is the hour with minimum zenith angle (sun highest),
        # midnight is 12 hours later. This correctly handles longitude offsets.
        # Solar noon = hour with minimum zenith angle. Manual scan avoids the
        # `arr[range]` + `ustrip.(...)` broadcast allocations.
        day_offset = (j - 1) * nhours
        noon_i = 1
        best_zen = solar_radiation_out.zenith_angle[day_offset + 1]
        for i in 2:nhours
            z = solar_radiation_out.zenith_angle[day_offset + i]
            if z < best_zen
                best_zen = z
                noon_i = i
            end
        end
        midnight_i = mod(noon_i - 1 + 12, nhours) + 1
        # Per-day state resets, split by what they touch so each TimeMode can opt in
        # independently. Phase reset matches Fortran MICROCLIMATE.f:1206-1209
        # (`qphase(:)=0; sumphase2(:)=0` every monthly-mode pass). Moisture/snow
        # resets are NonConsecutive-only — Fortran preserves these across passes
        # in monthly mode (verified: skipped OSUB returns at L353 before any
        # zeroing of moisture/snow accumulators).
        if reset_phase_per_iter(time_mode)
            ∑phase .= 0.0u"J"
            # PR #102: Fortran MICROCLIMATE.f:1206-1209 resets `qphase(:)=0` for
            # *all* nodes, including snow nodes — the within-day latent-heat
            # budget has no meaning across non-consecutive representative days.
            if !isnothing(snow_state)
                snow_state = setproperties(snow_state, (; sum_phase=0.0u"J/m^2"))
            end
        end
        if reset_moisture_per_day(time_mode)
            reset_day_soil_moisture!(moisture_mode, soil_moisture, initial_soil_moisture, j)
            reset_canopy_scratch!(canopy_model, buffers.canopy)
        end
        if reset_snow_per_day(time_mode)
            snow_state = initial_snow_state(snow_model)
            reset_snow_scratch!(snow_model, buffers.snow)
        end
        # Soil-temperature reset (TINS-style uniform fill from this day's mean reference
        # air temperature). Matches Fortran MICROCLIMATE.f:909-916: `T(1:ii) = TINS(1:ii, doy)`
        # fires when `IFINAL == 1`. NonConsecutiveDayMode resets every day; ConsecutiveDayMode
        # never resets after pre-loop init.
        if is_reset_day(time_mode, j)
            sub2_start = (iday-1)*nhours + 1
            sub2_stop  = iday*nhours
            # Compute TINS unconditionally so we can also use it for the snow-
            # node temperature reset. Matches Fortran SINEC.f line 130 which
            # writes TINS for every monthly day regardless of initial_soil_temperature.
            t_reset = _tins_mean_K(output.reference_temperature, sub2_start, sub2_stop)
            if isnothing(initial_soil_temperature)
                soil_temperatures = _filled_svec(t_reset, Nsoil)
            else
                soil_temperatures = SVector(ntuple(i -> initial_soil_temperature[i], Nsoil))
            end
            # PR #102: snow nodes also reset to the day's TINS mean (not 0°C),
            # so the spinup starts from the same near-air-temperature initial
            # condition that Fortran uses.
            snow_temperatures = init_snow_temperatures(snow_model, t_reset)
        end
        soil_temperatures = setindex(soil_temperatures, environment_instant.deep_soil_temperature, num_soil_nodes)
        use_multi_iter  = may_iterate(convergence)
        iter            = 0
        is_last_iter    = false
        soil_temperatures_prev_start   = soil_temperatures
        # Fortran MICROCLIMATE.f line 1203: T(I)=WORK(I+520) resets T to start-of-day
        # values after every SFODE call. Save initial conditions for reset.
        soil_temperatures_day_start    = soil_temperatures
        snow_temperatures_day_start = snow_temperatures
        canopy_source_temperature_day_start = canopy_source_temperature
        leaf_water_potential_day_start = leaf_water_potential
        snapshot_canopy_water!(canopy_model, buffers.canopy)
        # Snapshot day-start ∑phase into pre-allocated buffer (no copy alloc).
        for i in eachindex(∑phase)
            ∑phase_day_start[i] = ∑phase[i]
        end
        while !is_last_iter
            iter += 1
            soil_temperatures_iter_start = soil_temperatures
            is_last_iter = is_converged(convergence, iter, niter, soil_temperatures, soil_temperatures_prev_start)
            soil_temperatures_prev_start = soil_temperatures_iter_start
            # ConsecutiveDayMode with spinup_first_day: each iter restarts day 1
            # from soil_temperatures_day_start. NonConsecutiveDayMode (Fortran monthly): T continues
            # across spinup passes via the integrator's Y array, so don't reset.
            if iter_resets_T(time_mode)
                soil_temperatures = soil_temperatures_day_start
                snow_temperatures = snow_temperatures_day_start
                canopy_source_temperature = canopy_source_temperature_day_start
                leaf_water_potential = leaf_water_potential_day_start
                restore_canopy_water!(canopy_model, buffers.canopy)
            end
            ∑phase .= ∑phase_day_start  # restore carry-over (zeros under reset_phase_per_iter)
            # PR #102: also reset snow sum_phase at start of each iter when the
            # mode resets phase per-iter — Fortran resets `qphase` for all nodes.
            if !isnothing(snow_state) && reset_phase_per_iter(time_mode)
                snow_state = setproperties(snow_state, (; sum_phase=0.0u"J/m^2"))
            end
            soil_temperatures_before = soil_temperatures
            snow_temperatures_before = snow_temperatures
            soil_temperatures_output = soil_temperatures  # phase-transition-clamped temperatures for output (see NOTE below)

            # ── Pre-fill day j's row 1 with the start-of-day state (NMR convention).
            # NMR records state at minute (i-1)*60 of each day, so row 1 of each day
            # is the *initial* state at minute 0. Hour i's integration result is then
            # written to row i+1 below (state at minute i*60 = start of hour i+1).
            day_init_step = (j - 1) * length(hours) + 1
            if is_last_iter
                # soil_temperatures here is the state at the start of the *output* pass — for
                # ConsecutiveDayMode that equals soil_temperatures_day_start; for NonConsecutiveDayMode
                # it's the post-prior-spinup-pass state, which is what Fortran writes
                # at OUT(4) = T(1) at TIME=0 of the output pass.
                _write_row!(output.soil_temperature, day_init_step, soil_temperatures)
                output.ground_surface_water[day_init_step] = pool
                output.litter_water_content[day_init_step] = litter_water_content
                output.ground_standing_dew[day_init_step] = standing_dew
                output.ground_standing_frost[day_init_step] = standing_frost
                output.runoff[day_init_step] = runoff
                _write_row!(output.soil_moisture, day_init_step, soil_moisture)
                for i in eachindex(soil_moisture)
                    output.soil_water_potential[day_init_step, i] =
                        air_entry_water_potential[i] * (soil_saturation_moisture[i] / soil_moisture[i]) ^ campbell_b_parameter[i]
                end
                initialise_soil_humidity!(moisture_mode, output,
                    view(output.soil_water_potential, day_init_step, :), soil_temperatures)
                # Recompute longwave_sky from the forcing at minute 0 of day j so the
                # sky_temperature we record matches NMR's TIME=0 row exactly. The longwave_sky
                # variable in scope here may be stale from a previous iteration's last hour.
                env_init = get_instant(environment_day, environment_hourly, output, soil_moisture, day_init_step)
                # Same Fortran-aligned snow override (snow → emissivity 0.98) but
                # without the type-unstable conditional `merge` — use the
                # apply_snow_overrides helper from above.
                (; longwave_sky) = apply_snow_overrides(snow_model, snow_state, buffers.snow,
                    day_init_step, site, moisture_mode, soil_wetness, env_init,
                    longwave_model, vapour_pressure_equation)
                output.sky_temperature[day_init_step] = longwave_sky.sky_temperature
                update_soil_properties!(output, buffers.soil_properties, soil_properties_model;
                    soil_temperature=soil_temperatures, soil_moisture, soil_profile,
                    atmospheric_pressure=output.pressure[day_init_step],
                    step=day_init_step, vapour_pressure_equation,
                )
                _ground_heat_flux!(output, day_init_step, depths)
                # PR #102: snow is now recorded at `step` (the hour-loop index)
                # not at `day_init_step`. Matches Fortran OSUB convention where
                # snow is computed and output at the same TIME point it is
                # updated. Skip pre-filling snow here — the per-hour loop writes it.
            end

            # ── Set up first hour's inputs and initialize integrator for full day ──
            step = (j - 1) * length(hours) + 1
            environment_instant = get_instant(environment_day, environment_hourly, output, soil_moisture, step)
            soil_temperatures = setindex(soil_temperatures, environment_instant.deep_soil_temperature, num_soil_nodes)
            (; albedo, surface_emissivity, effective_wetness, longwave_sky) = apply_snow_overrides(
                snow_model, snow_state, buffers.snow, step, site, moisture_mode, soil_wetness, environment_instant,
                longwave_model, vapour_pressure_equation;
                is_last_iter)
            snow_present_step = n_snow > 0 && buffers.snow.snow_depth_hourly[step] > 0.0u"cm"
            ground_temperature = snow_present_step ? snow_temperatures[1] : soil_temperatures[1]
            rainfall_step = current_rainfall(rainfall_schedule; environment_instant, environment_hourly, step, i=1, midnight_i)
            if n_snow > 0
                # PR #102: on non-final iters (spinup) Fortran still maintains
                # `snowhr(methour)` and `snode` via the SNOWLAYER call inside
                # OSUB before the `IFINAL < ND` return — keep the depth array
                # populated so the ODE sees the same node geometry every iter.
                if !is_last_iter
                    buffers.snow.snow_depth_hourly[step] = snow_state.current_depth
                    snow_state = activate_snow_nodes!(snow_model, snow_state, buffers.snow, snow_temperatures, step)
                end
                compute_effective_depths!(snow_model, snow_state, buffers.snow, depths)
                ode_depths = buffers.snow.effective_depths
                first_active = findfirst(d -> d > 0u"cm", buffers.snow.node_depths)
                sync_temp = isnothing(first_active) ? soil_temperatures[1] : snow_temperatures[first_active]
                snow_temperatures = _sync_snow_to_active(snow_temperatures, first_active, sync_temp)
            else
                ode_depths = depths
            end
            soil_temperatures_hour_start = soil_temperatures
            snow_temperatures_hour_start = snow_temperatures
            ode_state = combine_ode_state(snow_temperatures, soil_temperatures, n_snow)
            ground = hour_ground(model.surface.litter_model;
                albedo, emissivity=surface_emissivity, longwave_absorption=longwave_model.ground_absorption,
                effective_wetness, snow_present=snow_present_step, litter_water_content)
            (; overrides, soil_temperatures, snow_temperatures, upward_radiation, litter_water) = solve_canopy_soil_hour!(ode_integrator, ground_temperature_solver, 1, ode_state,
                canopy_model, buffers.canopy, snow_model;
                snow_present=snow_present_step, canopy_source_temperature, ode_depths,
                longwave_sky, Q_freeze, snow_state,
                boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant,
                ground, ground_start_temperature=ground_temperature, rainfall = rainfall_step, leaf_water_potential,
                direct_horizontal_irradiance = output.global_radiation[step] * (1.0 - output.diffuse_fraction[step]),
                diffuse_horizontal_irradiance = output.global_radiation[step] * output.diffuse_fraction[step],
            )
            (; ground_shortwave_transmission, ground_downward_longwave, canopy_source_temperature, canopy_result,
                ground_air) = overrides
            # day_init_step == step here (both (j-1)*length(hours)+1) — the NMR
            # "state at minute 0" row is this hour's canopy result.
            if is_last_iter
                write_canopy_output!(canopy_model, output, buffers.canopy, canopy_result, day_init_step)
                write_upward_radiation!(output, upward_radiation, day_init_step)
            end

            for i in 1:length(hours)
                step = (j - 1) * length(hours) + i
                soil_temperatures_before = soil_temperatures_hour_start
                snow_temperatures_before = snow_temperatures_hour_start
                # canopy_result and ground_air hold this hour's values here; the
                # lookahead block below overwrites them with hour i+1's. Snapshot
                # first so rain/transpiration/soil-moisture below stay on hour i.
                current_hour_canopy_result = canopy_result
                current_hour_ground_air = ground_air
                current_hour_litter_water = litter_water

                # soil_temperatures/snow_temperatures already hold this hour's converged end-of-hour state
                # (computed by the day-init block or the previous iteration's
                # lookahead, via solve_canopy_soil_hour!).

                # ── Phase transition (final iteration only) ── # TODO this should happen every time but at present it doesn't in Fortran version so keeping the same for now
                if is_last_iter
                    # `apply_phase_transition` mutates `∑phase` (passed as
                    # `accumulated_latent_heat`) in place and returns the new T.
                    soil_temperatures = apply_phase_transition(snow_model, soil_freezing_model, soil_temperatures, soil_temperatures_before, buffers.phase_transition, ∑phase, soil_moisture, depths)
                    soil_temperatures_output = soil_temperatures
                    frozen_water_content!(soil_freezing_model, buffers.phase_transition, ∑phase, soil_moisture)
                end

                # ── Snow post-ODE: mass balance, clamping, node activation ──
                # Only on final iteration (Fortran OSUB returns before snow code on non-final iterations)
                snowfall_hour = 0.0u"cm"
                thermal_melt = 0.0u"cm"
                if n_snow > 0 && is_last_iter
                    # Evaluate evaporation at end-of-hour state (Fortran OSUB.f line 744)
                    Q_evap, _ = surface_convection_evaporation(evaporation_model;
                        boundary_layer_model,
                        surface_temperature=soil_temperatures[1],
                        air_temperature=environment_instant.reference_temperature,
                        wind_speed=environment_instant.reference_wind_speed,
                        relative_humidity=environment_instant.reference_humidity,
                        atmospheric_pressure=environment_instant.atmospheric_pressure,
                        roughness_length=environment_instant.ground_roughness_length,
                        reference_height=last(heights),
                        soil_wetness=effective_wetness,
                        vapour_pressure_equation,
                    )
                    snow_state, snowfall_hour, thermal_melt, rain_melt_snow = update_snow!(snow_model, snow_state, buffers.snow, snow_temperatures, snow_temperatures_before, environment_instant, step,
                        soil_temperatures[1], soil_temperatures_before[1], Q_evap;
                        rainfall_schedule, shade=environment_instant.shade, day_of_year=days[j])
                    # Fortran OSUB.f lines 938-943: QFREZE = melted*(1-snowmelt)*79.7/60/10000
                    # Only applied when DOY > 1 (Fortran guard). Fortran units: cal/(min·cm²).
                    # melt depth (cm) × water density (kg/m³ → kg/m²/cm) × Lf (J/kg) / 1 hr → W/m²
                    melt_factor = snow_model.snow_melt_factor
                    if days[j] > 1 && melt_factor <= 1.0
                        Q_freeze = uconvert(u"W/m^2", thermal_melt * water_density * LATENT_HEAT_FUSION / 1u"hr" * (1.0 - melt_factor))
                    else
                        Q_freeze = 0.0u"W/m^2"
                    end
                    # Fortran SNOWLAYER.f lines 67-71, 93-97: reset deactivated node temps to T(1)
                    prev_active = snow_state.active_nodes
                    snow_state = activate_snow_nodes!(snow_model, snow_state, buffers.snow, snow_temperatures, step)
                    if snow_state.active_nodes < prev_active
                        snow_temperatures = sync_inactive_snow_temps(snow_temperatures, buffers.snow)
                    end
                    snow_state, snow_temperatures, soil_surf_temp = snow_phase_transition(snow_model, snow_state, buffers.snow, snow_temperatures, snow_temperatures_before, environment_instant.atmospheric_pressure, soil_temperatures[1])
                    # NicheMapR-parity: skip the soil-surface clamp cascade
                    # from snow_phase_transition / clamp_snow_temperatures /
                    # freeze_new_snow. Keeping soil_temperatures[1] at its post-ODE value lets
                    # the next-hour snow_thermal_melt fire at the right hours
                    # and matches NicheMapR's monthly-snow output (mean depth
                    # diff 0.48 cm over 12 days vs 2.15 cm with cascade on).
                    snow_temperatures, _ = clamp_snow_temperatures(snow_temperatures, buffers.snow)
                    # NicheMapR-parity: see comment above on the soil-surface
                    # clamp cascade.
                    snow_temperatures, _ = freeze_new_snow(snow_model, snow_temperatures, buffers.snow, step)
                    # NicheMapR-parity: see comment above on the soil-surface
                    # clamp cascade.
                    snow_state = adjust_snow_near_nodes!(snow_model, snow_state, buffers.snow, snow_temperatures, step)
                    prev_active2 = snow_state.active_nodes
                    snow_state = activate_snow_nodes!(snow_model, snow_state, buffers.snow, snow_temperatures, step)
                    # Fortran SNOWLAYER.f: also reset temps after the second activation
                    if snow_state.active_nodes < prev_active2
                        snow_temperatures = sync_inactive_snow_temps(snow_temperatures, buffers.snow)
                    end
                end

                # ── Feed modified state back into integrator for next hour ──
                # Matches Fortran OSUB.f line 1087: t=tt (copies modified temps back to ODE state)
                if i < length(hours)
                    next_step = step + 1
                    environment_instant = get_instant(environment_day, environment_hourly, output, soil_moisture, next_step)
                    soil_temperatures = setindex(soil_temperatures, environment_instant.deep_soil_temperature, num_soil_nodes)
                    (; albedo, surface_emissivity, effective_wetness, longwave_sky) = apply_snow_overrides(
                        snow_model, snow_state, buffers.snow, next_step, site, moisture_mode, soil_wetness, environment_instant,
                        longwave_model, vapour_pressure_equation;
                        is_last_iter)
                    snow_present_next = n_snow > 0 && buffers.snow.snow_depth_hourly[next_step] > 0.0u"cm"
                    ground_temperature = snow_present_next ? snow_temperatures[1] : soil_temperatures[1]
                    rainfall_next = current_rainfall(rainfall_schedule; environment_instant, environment_hourly, step=next_step, i=i + 1, midnight_i)
                    if n_snow > 0
                        if !is_last_iter
                            buffers.snow.snow_depth_hourly[next_step] = snow_state.current_depth
                            snow_state = activate_snow_nodes!(snow_model, snow_state, buffers.snow, snow_temperatures, next_step)
                        end
                        compute_effective_depths!(snow_model, snow_state, buffers.snow, depths)
                        ode_depths = buffers.snow.effective_depths
                    else
                        ode_depths = depths
                    end
                    soil_temperatures_hour_start = soil_temperatures
                    snow_temperatures_hour_start = snow_temperatures
                    ode_state = combine_ode_state(snow_temperatures, soil_temperatures, n_snow)
                    ground = hour_ground(model.surface.litter_model;
                        albedo, emissivity=surface_emissivity, longwave_absorption=longwave_model.ground_absorption,
                        effective_wetness, snow_present=snow_present_next, litter_water_content)
                    (; overrides, soil_temperatures, snow_temperatures, upward_radiation, litter_water) = solve_canopy_soil_hour!(ode_integrator, ground_temperature_solver, i + 1, ode_state,
                        canopy_model, buffers.canopy, snow_model;
                        snow_present=snow_present_next, canopy_source_temperature, ode_depths,
                        longwave_sky, Q_freeze, snow_state,
                        boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant,
                        ground, ground_start_temperature=ground_temperature, rainfall = rainfall_next, leaf_water_potential,
                        direct_horizontal_irradiance = output.global_radiation[next_step] * (1.0 - output.diffuse_fraction[next_step]),
                        diffuse_horizontal_irradiance = output.global_radiation[next_step] * output.diffuse_fraction[next_step],
                    )
                    (; ground_shortwave_transmission, ground_downward_longwave, canopy_source_temperature, canopy_result,
                        ground_air) = overrides
                end
                ode_state = combine_ode_state(snow_temperatures, soil_temperatures, n_snow)
                set_soil_temperatures!(ode_integrator, ode_state)

                init_surface_fluxes!(boundary_layer_model, buffers, forcing, environment_instant.ground_roughness_length, heights, soil_temperatures, i)
                # Fortran OSUB.f: soil moisture runs only on final iteration (after line 353 guard)
                if is_last_iter
                    # Rain reaching the ground is post-canopy-interception throughfall, not raw rainfall.
                    rain = isnothing(current_hour_canopy_result) ? current_rainfall(rainfall_schedule;
                        environment_instant, environment_hourly=environment_hourly,
                        step, i, midnight_i,
                    ) : current_hour_canopy_result.ground_throughfall
                    # Fortran OSUB.f: apply rainmult to rainfall entering condep
                    if n_snow > 0
                        rain = rain * snow_model.rain_multiplier
                    end
                    # Pool update:
                    # Cold snow (air_temp < snow_threshold): rain → snowfall (handled in update_snow!); only thermal melt enters pool.
                    # Warm snow or no snow: rain passes through pack to soil surface, rain_melt snow water also drains to surface.
                    #   Fortran OSUB.f line 1116 zeros rainfallb when cursnow > 0 for non-hourly rain (mass conservation
                    #   violation — rain water discarded). Julia instead routes rain to pool, and also tracks rain_melt water
                    #   (snow melted by rain energy; OSUB.f line 950 subtracts rainmelt from cursnow but never adds it to condep
                    #   — another mass loss). Both rain and rain_melt water physically reach the soil surface.
                    snow_present = n_snow > 0 && buffers.snow.snow_depth_hourly[step] > 0.0u"cm"
                    # The litter catches its share of the rain before the rest reaches the soil
                    (; water_content, throughfall) = litter_water_step(model.surface.litter_model, litter_water_content;
                        current_hour_litter_water.vapor_flux, current_hour_litter_water.temperature, rain, duration=60.0u"minute",
                        buried=snow_present)
                    litter_water_content = water_content
                    rain = throughfall
                    snow_temp_threshold = n_snow > 0 ? snow_model.snow_temperature_threshold : 0.0u"°C"
                    melted_water = n_snow > 0 ? uconvert(u"kg/m^2", thermal_melt * 1.0u"g/cm^3") : 0.0u"kg/m^2"
                    rain_melt_water = n_snow > 0 ? uconvert(u"kg/m^2", rain_melt_snow * snow_state.density) : 0.0u"kg/m^2"
                    if snow_present && u"°C"(environment_instant.reference_temperature) < snow_temp_threshold
                        # Cold snow: rain absorbed into snowpack (handled in update_snow! as snowfall); only thermal melt enters pool
                        pool += melted_water
                    else
                        # Warm snow or no snow: rain + rain_melt water + thermal melt enter pool
                        pool += rain + rain_melt_water + melted_water
                    end
                    pool, runoff_increment = _split_runoff(pool, max_surface_pool)
                    runoff += runoff_increment
                    # Ground-absorbed solar for GarrattSegalCondensation's R_N term.
                    # min guards the final hour of the final day, where step+1 has no
                    # row (that transition's output is discarded anyway, see in_bounds below).
                    absorbed_solar_radiation = isnothing(current_hour_canopy_result) ?
                        (1.0 - albedo) * (1.0 - environment_instant.shade) * output.global_radiation[min(step + 1, length(output.global_radiation))] :
                        current_hour_canopy_result.ground_absorbed_shortwave
                    # Ground dew/frost: moisture-strategy-independent, so both
                    # DynamicSoilMoisture and PrescribedSoilMoisture see it.
                    # soil_temperatures_output, not soil_temperatures: the lookahead block below advances soil_temperatures one
                    # hour past environment_instant; soil_temperatures_output stays aligned with it.
                    (; pool, standing_dew, standing_frost, dew_formed, frost_formed, evaporation_potential, local_relative_humidity) =
                        ground_condensation_step!(buffers, boundary_layer_model;
                        environment_instant, soil_temperatures=soil_temperatures_output, pool, standing_dew, standing_frost,
                        condensation_model, evaporation_model, vapour_pressure_equation, snow_present,
                        actual_soil_wetness = effective_wetness,
                        sky_temperature = longwave_sky.sky_temperature, absorbed_solar_radiation,
                        reference_height = last(heights),
                        ground_air = current_hour_ground_air,
                        litter_vapor = current_hour_litter_water.vapor,
                    )
                    # Soil moisture physics; output write happens below at output_step
                    canopy_transpiration_potential = isnothing(current_hour_canopy_result) ? nothing : current_hour_canopy_result.canopy_potential_transpiration
                    (; pool, soil_moisture, soil_wetness, infil_out) = step_soil_moisture!(moisture_mode, buffers, soil_hydraulic_model;
                        soil_profile, depths, environment_instant, soil_temperatures, pool,
                        evaporation_potential, local_relative_humidity, soil_moisture, soil_wetness,
                        canopy_transpiration_potential, vapour_pressure_equation,
                        canopy_leaf_area_index = canopy_leaf_area_index(canopy_model),
                        frozen_water_content = buffers.phase_transition.frozen_water_content,
                    )
                    # Floor rather than exact molecular attribution: infiltration/runoff may
                    # have removed pool water that was standing dew without tracking which.
                    standing_dew = min(standing_dew, pool)
                    if !isnothing(infil_out)
                        leaf_water_potential = infil_out.leaf_water_potential
                    end
                end
                # Write hour i's result to step + 1 (NMR convention: state at minute i*60
                # belongs in row (j-1)*nhours + i + 1 = start of hour i+1). Skip when
                # step+1 would land at row 1 of a future day that is going to reset T —
                # the next day's pre-fill will overwrite that slot anyway.
                output_step = step + 1
                in_bounds = output_step <= ndays * length(hours)
                crosses_day = (i == length(hours))
                next_day_resets = crosses_day && j < ndays && is_reset_day(time_mode, j + 1)
                write_output = is_last_iter && in_bounds && !next_day_resets
                if write_output
                    output.ground_surface_water[output_step] = pool
                    output.litter_water_content[output_step] = litter_water_content
                    output.ground_dew[output_step] = dew_formed
                    output.ground_frost[output_step] = frost_formed
                    output.ground_standing_dew[output_step] = standing_dew
                    output.ground_standing_frost[output_step] = standing_frost
                    output.runoff[output_step] = runoff
                    _write_row!(output.soil_temperature, output_step, soil_temperatures_output)
                    output.sky_temperature[output_step] = longwave_sky.sky_temperature
                    write_canopy_output!(canopy_model, output, buffers.canopy, canopy_result, output_step)
                    write_upward_radiation!(output, upward_radiation, output_step)
                    update_soil_water!(output, soil_moisture, infil_out, output_step)
                    environment_instant = get_instant(environment_day, environment_hourly, output, soil_moisture, output_step)
                    update_soil_properties!(output, buffers.soil_properties, soil_properties_model;
                        soil_temperature=soil_temperatures, soil_moisture, soil_profile,
                        atmospheric_pressure=environment_instant.atmospheric_pressure, step=output_step, vapour_pressure_equation
                    )
                    _ground_heat_flux!(output, output_step, depths)
                end
                # PR #102: snow output writes at `step` (not `step+1`), matching
                # Fortran OSUB convention where snow is computed and recorded at
                # the same TIME point it is updated. Row 1 of each day is the
                # post-midnight-snowfall state.
                if is_last_iter && n_snow > 0 && step <= ndays * length(hours)
                    output.snow_fall[step]    = uconvert(u"cm/hr", snowfall_hour / 1.0u"hr")
                    output.snow_depth[step]   = uconvert(u"cm", buffers.snow.snow_depth_hourly[step])
                    # Corrected NicheMapR convention: stored density at row N uses
                    # the post-update depth and snow_age at hour N. Internally
                    # `snow_state.density` is the pre-update density (used for
                    # snowfall conversion and as `prevden` in the next hour's
                    # compaction ratio). Recompute for output only.
                    output.snow_density[step] = uconvert(u"g/cm^3",
                        evolve_snow_density(snow_model, snow_state))
                    _write_row!(output.snow_temperature, step, snow_temperatures)
                end
            end
        end
    end
    return output
end

# compute air temperature, wind speed and relative humidity profiles
function solve_air!(cache::MicroCache)
    mp = cache.problem
    output = cache.output
    solar_radiation_out = cache.buffers.solar_out
    (; hours, vapour_pressure_equation) = mp.model
    (; boundary_layer_model) = mp.model.atmosphere
    ground_roughness_lengths = mp.inputs.environment_daily.ground_roughness_length
    canopy_model = mp.model.canopy
    snow_model = mp.model.snow
    profile_buffers = cache.buffers.air_profile
    n_snow = n_snow_nodes(snow_model)
    for i in 1:size(output.profile.air_temperature, 1)
        (; displacement_height, roughness_length, thermal_roughness_model, temperature_anchor_height) =
            canopy_profile_origin(canopy_model, cache.buffers.canopy, ground_roughness_lengths[cld(i, length(hours))], boundary_layer_model)
        # PR #102: when snow is present, the boundary-layer surface is the
        # top of the snowpack (snow node 1) not the soil surface.
        has_snow = n_snow > 0 && output.snow_depth[i] > 0.0u"cm"
        ground_surface_temperature = has_snow ?
            u"°C"(output.snow_temperature[i, 1]) :
            u"°C"(output.soil_temperature[i, 1])
        surface_temperature = profile_surface_temperature(canopy_model, output, i, ground_surface_temperature)
        surface_relative_humidity = profile_surface_humidity(canopy_model, output, i)
        environment_instant = (;
            atmospheric_pressure=output.pressure[i],
            reference_temperature=output.reference_temperature[i],
            reference_wind_speed=output.reference_wind_speed[i],
            reference_humidity=output.reference_humidity[i],
            zenith_angle=solar_radiation_out.zenith_angle[i],
        )
        result = atmospheric_surface_profile!(boundary_layer_model, profile_buffers; environment_instant, surface_temperature, vapour_pressure_equation, displacement_height, roughness_length, thermal_roughness_model, temperature_anchor_height, surface_relative_humidity)
        _write_row!(output.profile.air_temperature,   i, result.air_temperature)
        _write_row!(output.profile.wind_speed,        i, result.wind_speed)
        _write_row!(output.profile.relative_humidity, i, result.relative_humidity)
        output.profile.convective_heat_flux[i]  = result.convective_heat_flux
        output.profile.friction_velocity[i]     = result.friction_velocity
    end
end

# The soil solver works on one vector of plain numbers, in these units, so any SciML solver
# can use it. Only the functions below know that.
const SOIL_STATE_UNITS = (; temperature=u"K", time=u"minute")

in_soil_state_units(value::Unitful.Temperature) = ustrip(SOIL_STATE_UNITS.temperature, value)
in_soil_state_units(value::Unitful.Time) = ustrip(SOIL_STATE_UNITS.time, value)
in_soil_state_units(value::Unitful.Quantity) =
    throw(ArgumentError("the soil solver takes temperatures and times in units, not $(unit(value))"))
in_soil_state_units(value) = value

# The solver's options: temperatures there are tolerances, differences rather than absolute
# temperatures, so 1e-3 °C is 1e-3 K
soil_solver_option(value::Unitful.Temperature) = ustrip(SOIL_STATE_UNITS.temperature, value - zero(value))
soil_solver_option(value) = in_soil_state_units(value)

# What the solver calls: `soil_energy_balance`, with plain numbers going in and coming out
struct SoilStateEquation{N} end

soil_temperatures(::SoilStateEquation{N}, state) where N = map(temperature -> temperature * SOIL_STATE_UNITS.temperature, SVector{N}(state))

function (equation::SoilStateEquation)(warming_rate, state, inputs, time)
    rates = soil_energy_balance(soil_temperatures(equation, state), inputs, time * SOIL_STATE_UNITS.time)
    warming_rate .= map(rate -> ustrip(SOIL_STATE_UNITS.temperature / SOIL_STATE_UNITS.time, rate), rates)
    return nothing
end

function allocate_ode_integrator(model::SoilHeatTransport1D, soil_temperatures::SVector{N}, inputs_proto) where N
    equation = SoilStateEquation{N}()
    # Each node only touches its neighbours, so implicit solvers can find their Jacobian
    # from three evaluations, and solve it quickly
    function_with_structure = ODEFunction{true,SciMLBase.FullSpecialize}(equation;
        jac_prototype=Tridiagonal(zeros(N - 1), zeros(N), zeros(N - 1)), colorvec=[mod1(node, 3) for node in 1:N])
    # Full-day integration (0-1440 min), matching Fortran SFODE which integrates
    # continuously. Hourly bookkeeping is done via step!/add_tstop! in the day loop.
    day = (0.0, in_soil_state_units(1440.0u"minute"))
    problem = ODEProblem{true,SciMLBase.FullSpecialize}(function_with_structure, collect(map(in_soil_state_units, soil_temperatures)), day, inputs_proto)
    return SciMLBase.init(problem, model.ode_solver;
        save_everystep=false, save_start=false, save_end=false, dt=first_soil_step(model), map(soil_solver_option, model.ode_kwargs)...)
end

# The soil solver's first step, the same for every solve so that results never depend on an earlier one
first_soil_step(model::SoilHeatTransport1D) = in_soil_state_units(get(model.ode_kwargs, :dt, 0.1u"minute"))

# Restarts the soil solver from `temperatures` at `time`, clearing its stored derivative; only multistep solvers rebuild their history.
# It starts from the same first step every time, so a solve depends only on its own state.
function restart_soil_solver!(integrator, temperatures, time)
    SciMLBase.reinit!(integrator, map(in_soil_state_units, temperatures);
        t0=in_soil_state_units(time), erase_sol=false, reset_dt=false, reinit_cache=ismultistep(integrator.alg))
    integrator.dt = first_soil_step(integrator.p.model.soil.energy_model)
    SciMLBase.set_proposed_dt!(integrator, integrator.dt)
    SciMLBase.derivative_discontinuity!(integrator, true)
    return integrator
end

# Replaces the temperatures in the soil solver, without restarting it
function set_soil_temperatures!(integrator, temperatures)
    integrator.u .= map(in_soil_state_units, temperatures)
    SciMLBase.derivative_discontinuity!(integrator, true)
    return integrator
end

# Steps to the end of the hour and returns the temperatures, clamped to
# [-81 °C, maximum_surface_temperature] after each step.
function step_to_hour!(integrator, hour_index)
    target_t = in_soil_state_units(hour_index * 60.0u"minute")
    SciMLBase.add_tstop!(integrator, target_t)
    T_lo = in_soil_state_units(-81.0u"°C")
    T_hi = in_soil_state_units(integrator.p.model.soil.energy_model.maximum_surface_temperature)
    while integrator.t < target_t - 1e-10
        SciMLBase.step!(integrator)
        return_code = SciMLBase.check_error(integrator)
        if !SciMLBase.successful_retcode(return_code)
            error("Soil solver failed with $return_code at $(integrator.t * SOIL_STATE_UNITS.time)")
        end
        if any(temperature -> !(T_lo <= temperature <= T_hi), integrator.u)
            clamp!(integrator.u, T_lo, T_hi)
            copyto!(integrator.uprev, integrator.u)
            SciMLBase.derivative_discontinuity!(integrator, true)
        end
    end
    # Snow nodes above the snow surface hold still in the solver. They take the surface
    # temperature here. No derivative depends on them, so the solver state stays valid.
    surface = first_active_node(integrator.p, soil_temperatures(integrator.f.f, integrator.u), integrator.t * SOIL_STATE_UNITS.time)
    for node in 1:surface-1
        integrator.u[node] = integrator.u[surface]
    end
    return soil_temperatures(integrator.f.f, integrator.u)
end

# Integrates the soil over hour `hour_index` from `hour_state`
function integrate_soil_hour!(integrator, hour_state, hour_index)
    restart_soil_solver!(integrator, hour_state, (hour_index - 1) * 60.0u"minute")
    return step_to_hour!(integrator, hour_index)
end

allocate_ground_temperature(::NoCanopy, integrator, hour_state) = nothing
allocate_ground_temperature(model::MultilayerCanopy, integrator, hour_state) =
    allocate_ground_temperature(model.convergence_model.ground_temperature_model, integrator, hour_state)
allocate_ground_temperature(::IntegratedGroundTemperature, integrator, hour_state) = nothing
allocate_ground_temperature(::HourStartGroundTemperature, integrator, hour_state) = nothing
function allocate_ground_temperature(model::PredictedGroundTemperature{K}, integrator, hour_state) where K
    hour = surface_node_hour(integrator, hour_state, 1, 1)
    problem = NonlinearProblem{false}(surface_node_residual, predicted_start(SVector{K}, hour), hour)
    return init(problem, model.solver; abstol=ustrip(u"K", model.tolerance))
end

ground_temperature(::IntegratedGroundTemperature, ::Nothing, integrator, hour_state, hour_index; surface_node) =
    integrate_soil_hour!(integrator, hour_state, hour_index)[surface_node]

ground_temperature(::HourStartGroundTemperature, ::Nothing, integrator, hour_state, hour_index; surface_node) =
    hour_state[surface_node]

function ground_temperature(::PredictedGroundTemperature{K}, solver, integrator, hour_state::SVector{N}, hour_index;
    surface_node,
) where {K,N}
    first_active = first_active_node(integrator.p, hour_state, hour_index * 60.0u"minute")
    if first_active + K - 1 > N
        throw(ArgumentError(
            "PredictedGroundTemperature predicts $K nodes, but only $(N - first_active + 1) are at or below the surface"))
    end
    hour = surface_node_hour(integrator, hour_state, first_active, hour_index)
    SciMLBase.reinit!(solver, predicted_start(SVector{K}, hour); p=hour)
    solution = solve!(solver)
    if !SciMLBase.successful_retcode(solution)
        error("PredictedGroundTemperature failed with $(solution.retcode) in hour $hour_index")
    end
    return with_predicted(solution.u .* u"K", hour)[surface_node]
end

surface_node_hour(integrator, hour_state, first_active, hour_index) =
    (; inputs=integrator.p, hour_state, first_active, hour_end=hour_index * 60.0u"minute")

# The predicted nodes' temperatures at the start of the hour, in kelvin
predicted_start(::Type{SVector{K}}, (; hour_state, first_active)) where K =
    SVector{K}(ntuple(i -> ustrip(u"K", hour_state[first_active + i - 1]), Val(K)))

# The predicted nodes at `temperatures`, the nodes above the surface following it, and the
# deeper nodes at the start of the hour
function with_predicted(temperatures::SVector{K}, (; hour_state, first_active)) where K
    N = length(hour_state)
    return SVector{N}(ntuple(Val(N)) do node
        if node < first_active
            temperatures[1]
        elseif node < first_active + K
            temperatures[node - first_active + 1]
        else
            oftype(temperatures[1], hour_state[node])
        end
    end)
end

# One backward Euler step over the hour for the predicted nodes, in kelvin
function surface_node_residual(temperatures_in_kelvin::SVector{K}, hour) where K
    (; inputs, hour_state, first_active, hour_end) = hour
    rates = soil_energy_balance(with_predicted(temperatures_in_kelvin .* u"K", hour), inputs, hour_end)
    start = predicted_start(SVector{K}, hour)
    return SVector{K}(ntuple(Val(K)) do i
        temperatures_in_kelvin[i] - start[i] - ustrip(u"K", rates[first_active + i - 1] * 60.0u"minute")
    end)
end

# Solves the canopy and the soil together for one hour. The canopy's solver asks `soil_hour!`
# for the ground temperature on each pass, from the hour's start state.
# The soil then runs once more, with the canopy's solved boundary.
function solve_canopy_soil_hour!(ode_integrator, ground_temperature_solver, hour_index, hour_ode_state,
    canopy_model, canopy_buffers, snow_model;
    snow_present, ground, ground_start_temperature, canopy_source_temperature, ode_depths, longwave_sky, Q_freeze, snow_state,
    boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant,
    rainfall, leaf_water_potential, direct_horizontal_irradiance, diffuse_horizontal_irradiance,
)
    function set_ground_boundary!(ground_boundary)
        set_hourly_inputs!(ode_integrator, HourlySoilEnergyInputs(;
            depths=ode_depths, environment_instant, ground, longwave_sky, Q_freeze, snow_state,
            ground_shortwave_transmission=ground_boundary.ground_shortwave_transmission,
            ground_downward_longwave=ground_boundary.ground_downward_longwave,
            ground_air=ground_boundary.ground_air,
        ))
    end
    surface_node = snow_present ? 1 : _n_snow(snow_model) + 1
    function soil_hour!(ground_temperature_model, ground_boundary)
        set_ground_boundary!(ground_boundary)
        return ground_temperature(ground_temperature_model, ground_temperature_solver, ode_integrator, hour_ode_state, hour_index; surface_node)
    end
    overrides = apply_canopy_overrides(canopy_model, canopy_buffers, soil_hour!;
        boundary_layer_model, site, vapour_pressure_equation, soil_hydraulic_model, environment_instant,
        ground, ground_temperature=ground_start_temperature, canopy_source_temperature, rainfall, direct_horizontal_irradiance,
        diffuse_horizontal_irradiance, leaf_water_potential)
    set_ground_boundary!(overrides)
    # The ground at the start of the hour, which the upward radiation and the litter's water both take
    hour_start_conditions = ground_conditions(ode_integrator.p,
        interpolate_forcings(ode_integrator.p.forcing, (hour_index - 1) * 60.0u"minute"))
    upward_radiation = surface_upward_radiation(canopy_model, canopy_buffers, ode_integrator.p, hour_start_conditions,
        ground_start_temperature)
    litter_water = litter_water_exchange(ground, hour_start_conditions, ground_start_temperature)
    snow_temperatures, soil_temperatures = split_ode_state(snow_model,
        integrate_soil_hour!(ode_integrator, hour_ode_state, hour_index))
    return (; overrides, soil_temperatures, snow_temperatures, upward_radiation, litter_water)
end

function update_soil_properties!(output, soil_properties_buffers, soil_properties_model; step, kw...)
    (; bulk_thermal_conductivity, bulk_heat_capacity, bulk_density) = soil_properties!(soil_properties_buffers, soil_properties_model; kw...)

    _write_row!(output.soil_thermal_conductivity, step, bulk_thermal_conductivity)
    _write_row!(output.soil_heat_capacity,        step, bulk_heat_capacity)
    _write_row!(output.soil_bulk_density,         step, bulk_density)

    return output
end

# Explicit-loop row write into a Matrix. Avoids the SubArray + Broadcasted
# heap allocations from `arr[step, :] .= vec` since matrices are column-major.
@inline function _write_row!(arr::AbstractMatrix, step::Int, src::AbstractVector)
    for i in eachindex(src)
        arr[step, i] = src[i]
    end
    return arr
end

# Explicit-loop column read from a Matrix into a Vector. Avoids the
# `dst .= arr[:, col]` SubArray + Broadcasted heap allocations.
@inline function _read_col!(dst::AbstractVector, arr::AbstractMatrix, col::Int)
    for i in eachindex(dst)
        dst[i] = arr[i, col]
    end
    return dst
end

# Fourier's law between the top two soil nodes, downward-positive (matches
# flux-tower Fg convention). Call once soil_temperature/soil_thermal_conductivity
# are both written for `step`.
_ground_heat_flux!(output, step, depths) = output.ground_heat_flux[step] =
    output.soil_thermal_conductivity[step, 1] *
    (output.soil_temperature[step, 1] - output.soil_temperature[step, 2]) /
    (depths[2] - depths[1])

write_canopy_output!(::NoCanopy, output, canopy_buffers, canopy_result, step) = nothing

# The radiation leaving the top of the surface under `conditions`, as
# `(; shortwave, longwave)`: the canopy top under a canopy, else the ground's surface at
# `ground_temperature`. The shaded ground sends back what reaches it.
function surface_upward_radiation(::NoCanopy, canopy_buffers, soil_inputs, conditions, ground_temperature)
    (; direct_shortwave, diffuse_shortwave, downward_longwave, exposed_fraction) = conditions
    surface = ground_surface(soil_inputs.hourly.ground, conditions, ground_temperature)
    shortwave = reflected_shortwave(surface.reflectance, direct_shortwave, diffuse_shortwave)
    longwave = (1.0 - exposed_fraction) * downward_longwave +
        exposed_fraction * (surface.longwave_reflectance * downward_longwave + surface.emitted_longwave)
    return (; shortwave, longwave)
end
surface_upward_radiation(::MultilayerCanopy, canopy_buffers, soil_inputs, conditions, ground_temperature) =
    (; shortwave=first(canopy_buffers.shortwave.boundary_upward_shortwave),
       longwave=first(canopy_buffers.longwave.boundary_upward_longwave))

reflected_shortwave(reflectance::Number, direct, diffuse) = reflectance * (direct + diffuse)
reflected_shortwave(reflectance::GroundShortwaveReflectance, direct, diffuse) = reflectance.direct * direct + reflectance.diffuse * diffuse

function write_upward_radiation!(output, upward_radiation, step)
    output.upward_shortwave[step] = upward_radiation.shortwave
    output.upward_longwave[step] = upward_radiation.longwave
    return nothing
end

# Total canopy sensible/latent heat flux (W/m^2 ground area), summed over
# layers -- latent evaluated at each layer's own leaf temperature.
function _sum_canopy_fluxes(leaf)
    (; sensible_heat_flux, evaporation_mass_flux, leaf_temperature) = leaf
    sensible = zero(typeof(1.0u"W/m^2"))
    latent = zero(typeof(1.0u"W/m^2"))
    for i in eachindex(sensible_heat_flux)
        sensible += sensible_heat_flux[i]
        latent += uconvert(u"W/m^2", evaporation_mass_flux[i] * enthalpy_of_vaporisation(leaf_temperature[i]))
    end
    return sensible, latent
end

function write_canopy_output!(::MultilayerCanopy, output, canopy_buffers, canopy_result, step)
    output.canopy.ground_absorbed_shortwave[step] = canopy_result.ground_absorbed_shortwave
    output.canopy.ground_absorbed_longwave[step] = canopy_result.ground_absorbed_longwave
    output.canopy.net_absorbed_shortwave[step] = canopy_result.net_absorbed_shortwave
    output.canopy.net_absorbed_longwave[step] = canopy_result.net_absorbed_longwave
    output.canopy.ground_throughfall[step] = canopy_result.ground_throughfall
    output.canopy.iterations[step] = canopy_result.iterations
    output.canopy.friction_velocity[step] = canopy_result.friction_velocity
    output.canopy.obukhov_length[step] = canopy_result.obukhov_length
    output.canopy.displacement_height[step] = canopy_result.displacement_height
    output.canopy.canopy_top_air_temperature[step] = canopy_result.canopy_top_air_temperature
    output.canopy.canopy_top_relative_humidity[step] = canopy_result.canopy_top_relative_humidity
    _write_row!(output.canopy.leaf_temperature, step, canopy_buffers.leaf.leaf_temperature)
    _write_row!(output.canopy.air_temperature, step, canopy_buffers.air_profile.air_temperature)
    _write_row!(output.canopy.wind_speed, step, canopy_buffers.wind.wind_speed)
    _write_row!(output.canopy.relative_humidity, step, canopy_buffers.air_profile.relative_humidity)
    _write_row!(output.canopy.boundary_downward_shortwave, step, canopy_buffers.shortwave.boundary_downward_shortwave)
    _write_row!(output.canopy.boundary_upward_shortwave, step, canopy_buffers.shortwave.boundary_upward_shortwave)
    _write_row!(output.canopy.boundary_downward_longwave, step, canopy_buffers.longwave.boundary_downward_longwave)
    _write_row!(output.canopy.boundary_upward_longwave, step, canopy_buffers.longwave.boundary_upward_longwave)
    _write_row!(output.canopy.absorbed_radiation, step, canopy_buffers.leaf.absorbed_radiation)
    _write_row!(output.canopy.net_balance, step, canopy_buffers.leaf.net_balance)
    output.canopy.canopy_sensible_heat_flux[step], output.canopy.canopy_latent_heat_flux[step] =
        _sum_canopy_fluxes(canopy_buffers.leaf)
    output.canopy.ground_sensible_heat_flux[step] = canopy_result.ground_sensible_heat_flux
    output.canopy.ground_latent_heat_flux[step] = canopy_result.ground_latent_heat_flux
    _write_row!(output.canopy.leaf_dew, step, canopy_buffers.leaf.leaf_dew_formed)
    _write_row!(output.canopy.leaf_frost, step, canopy_buffers.leaf.leaf_frost_formed)
    if !isnothing(canopy_buffers.interception)
        _write_row!(output.canopy.leaf_surface_water, step, canopy_buffers.interception.leaf_surface_water)
        _write_row!(output.canopy.leaf_standing_dew, step, canopy_buffers.interception.leaf_standing_dew)
        _write_row!(output.canopy.leaf_standing_frost, step, canopy_buffers.interception.leaf_standing_frost)
    end
    return nothing
end

function update_soil_water!(output, soil_moisture, infil_out, step)
    _write_row!(output.soil_moisture, step, soil_moisture)
    if !isnothing(infil_out)
        _write_row!(output.soil_water_potential, step, infil_out.soil_water_potential)
        _write_row!(output.soil_humidity, step, infil_out.soil_humidity)
    end
    return output
end

# ── Soil moisture stepping dispatch ───────────────────────────────────────

function step_soil_moisture!(mode::DynamicSoilMoisture, buffers, soil_hydraulic_model;
    soil_profile, depths, environment_instant, soil_temperatures, pool,
    evaporation_potential, local_relative_humidity, soil_moisture, soil_wetness,
    canopy_transpiration_potential=nothing, canopy_leaf_area_index=nothing,
    vapour_pressure_equation=GoffGratch(), frozen_water_content,
)
    (; infil_out, soil_wetness, pool, soil_moisture) = soil_water_balance!(buffers, soil_hydraulic_model, mode;
        soil_profile, depths, pool, evaporation_potential, local_relative_humidity, soil_moisture,
        soil_temperatures, frozen_water_content,
        vapour_pressure_equation, canopy_transpiration_potential, canopy_leaf_area_index, environment_instant,
    )
    return (; pool, soil_moisture, soil_wetness, infil_out)
end

step_soil_moisture!(::PrescribedSoilMoisture, args...; pool, soil_moisture, soil_wetness, kw...) =
    (; pool, soil_moisture, soil_wetness, infil_out=nothing)

"""
Build a single `Forcing` whose 8 `ScaledInterpolation`s wrap freshly-allocated
25-element coefficient buffers. Built ONCE in `init` and reused across every
day-iter via `update_forcing_day!` which only mutates the underlying `itp.coefs`.

Fortran MICROCLIMATE.f lines 843-852: 25 interpolation nodes (0,60,...,1440).
The 25th node repeats the 24th hour's value (TD(36)=TAIRhr1(DOYF)).
"""
function allocate_forcing(output, solar_radiation_out)
    tspan = 0.0:60:(60*24)  # 0, 60, ..., 1440
    _scaled(buf) = scale(interpolate(buf, BSpline(Interpolations.Linear())), tspan)
    return Forcing(
        _scaled(zeros(eltype(output.global_radiation), 25)),                  # solar
        _scaled(zeros(eltype(solar_radiation_out.zenith_angle), 25)),         # zenith
        _scaled(zeros(eltype(solar_radiation_out.zenith_slope_angle), 25)),   # slope_zenith
        _scaled(zeros(typeof(1.0u"K"), 25)),                                  # temperature
        _scaled(zeros(eltype(output.reference_wind_speed), 25)),              # wind
        _scaled(zeros(eltype(output.reference_humidity), 25)),                # humidity
        _scaled(zeros(eltype(output.cloud_cover), 25)),                       # cloud
        _scaled(zeros(eltype(output.pressure), 25)),                          # pressure
        _scaled(zeros(eltype(output.diffuse_fraction), 25)),                  # diffuse_fraction
    )
end

@inline function _copy_day_into!(coefs::AbstractVector, src::AbstractVector, sub1::AbstractRange)
    for (k, i) in enumerate(sub1)
        coefs[k] = src[i]
    end
    coefs[25] = src[last(sub1)]  # 25th node repeats hour 24
    return nothing
end

@inline function _copy_day_into!(coefs::AbstractVector, src::AbstractVector, sub1::AbstractRange, ::typeof(uconvert), unit)
    for (k, i) in enumerate(sub1)
        coefs[k] = uconvert(unit, src[i])
    end
    coefs[25] = uconvert(unit, src[last(sub1)])
    return nothing
end

"""
Update the in-place `Forcing` for day `iday` by writing into each
`itp.coefs` buffer. No allocation.
"""
function update_forcing_day!(forcing::Forcing, solar_radiation_out, output, iday::Int)
    nhours = 24
    sub1 = (iday*nhours - nhours + 1):(iday*nhours)
    # `forcing.<field>.itp.coefs` is the 25-element buffer underneath the
    # ScaledInterpolation, mutated in place.
    _copy_day_into!(forcing.solar.itp.coefs,            output.global_radiation,                sub1)
    _copy_day_into!(forcing.zenith.itp.coefs,           solar_radiation_out.zenith_angle,       sub1)
    _copy_day_into!(forcing.slope_zenith.itp.coefs,     solar_radiation_out.zenith_slope_angle, sub1)
    _copy_day_into!(forcing.temperature.itp.coefs,      output.reference_temperature,           sub1, uconvert, u"K")
    _copy_day_into!(forcing.wind.itp.coefs,             output.reference_wind_speed,            sub1)
    _copy_day_into!(forcing.humidity.itp.coefs,         output.reference_humidity,              sub1)
    _copy_day_into!(forcing.cloud.itp.coefs,            output.cloud_cover,                     sub1)
    _copy_day_into!(forcing.pressure.itp.coefs,         output.pressure,                        sub1)
    _copy_day_into!(forcing.diffuse_fraction.itp.coefs, output.diffuse_fraction,                sub1)
    return forcing
end


# TODO these functions are a bit silly
function get_day(environment_daily, iday)
    # TODO: standardise all these names
    environment_day = (;
        leaf_area_index = environment_daily.leaf_area_index[iday],
        shade = environment_daily.shade[iday], # daily shade (fractional)
        surface_emissivity = environment_daily.surface_emissivity[iday],
        cloud_emissivity = environment_daily.cloud_emissivity[iday], # - cloud emissivity
        soil_wetness = environment_daily.soil_wetness[iday], # set up vector of soil wetness for each day
        deep_soil_temperature = u"K"(environment_daily.deep_soil_temperature[iday]), # daily deep soil temperature (°C)
        rainfall = environment_daily.rainfall[iday],
        albedo = environment_daily.albedo[iday],
        ground_roughness_length = environment_daily.ground_roughness_length[iday],
    )
end

# Type-stable accessor for optional daily fields. Branches on whether the
# field is `nothing` so the inferred return type is concrete per call site.
@inline _maybe_indexed(::Nothing, _) = nothing
@inline _maybe_indexed(v, iday) = v[iday]

# environment_hourly itself can also be nothing (minmax-driven problems) --
# dispatch on that first, then _maybe_indexed handles the field-level case.
@inline _maybe_hourly_longwave(::Nothing, _) = nothing
@inline _maybe_hourly_longwave(environment_hourly, i) = _maybe_indexed(environment_hourly.longwave_radiation, i)

function get_instant(environment_day, environment_hourly, output, soil_moisture, i)
    return (;
        environment_day...,
        # TODO getting data from output means it being correct depends on
        # order of operations in the solve. We need an itermediate object instead
        atmospheric_pressure = output.pressure[i],
        reference_temperature = output.reference_temperature[i],
        reference_wind_speed = output.reference_wind_speed[i],
        reference_humidity = output.reference_humidity[i],
        zenith_angle = output.solar_radiation.zenith_angle[i],
        cloud_cover = output.cloud_cover[i],
        global_radiation = output.global_radiation[i],
        # User-supplied downward longwave (e.g. reanalysis output such as
        # ERA5/BARRA, not necessarily a direct measurement), read by
        # precompute_longwave_sky in preference to the cloud_cover-derived
        # estimate when available.
        longwave_radiation = _maybe_hourly_longwave(environment_hourly, i),
        soil_moisture=soil_moisture,
    )
end

# Generic per-layer field selection used by `soil_properties!`. The
# variant-specific method (`maybegetindex(::CampbelldeVriesSoilProperties, i)`)
# lives in `soil_properties/campbell_devries.jl`.
maybegetindex(props::NamedTuple, i::Int) = map(p -> maybegetindex(p, i), props)
maybegetindex(val::Number, i::Int) = val
maybegetindex(vals::AbstractArray, i::Int) = vals[i]
