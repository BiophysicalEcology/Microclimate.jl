Unitful.@derived_dimension AreaPower Unitful.𝐌 * Unitful.𝐓^-3

# The solver works on one vector of plain numbers, in these units
const CANOPY_STATE_UNITS = (; temperature=u"K", vapor_density=u"g/m^3", inverse_obukhov_length=u"m^-1", leaf_balance=u"W/m^2")

in_state_units(value::Unitful.Temperature) = ustrip(CANOPY_STATE_UNITS.temperature, value)
in_state_units(value::Unitful.Density) = ustrip(CANOPY_STATE_UNITS.vapor_density, value)
in_state_units(value::Unitful.Wavenumber) = ustrip(CANOPY_STATE_UNITS.inverse_obukhov_length, value)
in_state_units(value::AreaPower) = ustrip(CANOPY_STATE_UNITS.leaf_balance, value)

# The solver's vector holds a leaf temperature, air temperature and vapor density for each
# layer, then one ground temperature and one inverse Obukhov length. Only the three functions
# below know that layout.
canopy_state_length(layer_count) = 3layer_count + 2

"""
    pack_canopy_state!(state, leaf_temperature, air_temperature, vapor_density, ground_temperature, inverse_obukhov_length)

Writes one value of each kind per layer, the ground temperature and the inverse Obukhov length
into the solver's vector.
"""
function pack_canopy_state!(state, leaf_temperature, air_temperature, vapor_density, ground_temperature, inverse_obukhov_length)
    layer_count = length(leaf_temperature)
    for layer in 1:layer_count
        state[layer] = in_state_units(leaf_temperature[layer])
        state[layer_count + layer] = in_state_units(air_temperature[layer])
        state[2layer_count + layer] = in_state_units(vapor_density[layer])
    end
    state[end - 1] = in_state_units(ground_temperature)
    state[end] = in_state_units(inverse_obukhov_length)
    return state
end

"""
    unpack_canopy_state!(buffers, state)

Writes the solver's vector into the leaf temperature, air temperature and vapor density in
`buffers`, and returns `(; ground_temperature, inverse_obukhov_length)`.
"""
function unpack_canopy_state!(buffers, state)
    (; leaf_temperature) = buffers.leaf
    (; current_air_temperature, current_vapor_density) = buffers.air_profile
    layer_count = length(leaf_temperature)
    for layer in 1:layer_count
        leaf_temperature[layer] = state[layer] * CANOPY_STATE_UNITS.temperature
        current_air_temperature[layer] = state[layer_count + layer] * CANOPY_STATE_UNITS.temperature
        current_vapor_density[layer] = state[2layer_count + layer] * CANOPY_STATE_UNITS.vapor_density
    end
    return (; ground_temperature=state[end - 1] * CANOPY_STATE_UNITS.temperature,
        inverse_obukhov_length=state[end] * CANOPY_STATE_UNITS.inverse_obukhov_length)
end

# A solver's vector with the same value for every layer, for the limits and scales that depend
# only on the kind of value
canopy_state_filled(layer_count, leaf_temperature, air_temperature, vapor_density, ground_temperature, inverse_obukhov_length) =
    pack_canopy_state!(zeros(canopy_state_length(layer_count)), fill(leaf_temperature, layer_count),
        fill(air_temperature, layer_count), fill(vapor_density, layer_count), ground_temperature, inverse_obukhov_length)

"""
    allocate_canopy_residual(layer_count)

Vectors for how far each layer is from solved, written by [`evaluate_canopy!`](@ref):

- `leaf_balance`: each leaf's net energy balance per unit leaf area. Zero in a layer without leaves.
- `leafless_temperature_difference`: leaf minus air temperature in a layer without leaves, which
  has no energy balance of its own. Zero everywhere else.
- `air_temperature`: air temperature minus what the air-profile model gets from the leaves.
- `vapor_density`: vapor density minus what the air-profile model gets from the leaves.
- `inverse_obukhov_length`: one value for the canopy, minus what the canopy's heat flux implies.
"""
allocate_canopy_residual(layer_count) = (;
    leaf_balance=zeros(typeof(0.0u"W/m^2"), layer_count),
    leafless_temperature_difference=zeros(typeof(0.0u"K"), layer_count),
    air_temperature=zeros(typeof(0.0u"K"), layer_count),
    vapor_density=zeros(typeof(0.0u"g/m^3"), layer_count),
    inverse_obukhov_length=Ref(0.0u"m^-1"))

# Marks an evaluation as unusable, so that the solver treats it as an overshoot
function invalidate_canopy_residual!(residual)
    fill!(residual.leaf_balance, NaN * u"W/m^2")
    fill!(residual.leafless_temperature_difference, NaN * u"K")
    fill!(residual.air_temperature, NaN * u"K")
    fill!(residual.vapor_density, NaN * u"g/m^3")
    residual.inverse_obukhov_length[] = NaN * u"m^-1"
    return residual
end

"""
    GROUND_AREA

The area of ground under the modelled canopy column. Layer results are fluxes per unit of this
area. It only converts to and from HeatExchange.jl, which works with whole areas and flows.
"""
const GROUND_AREA = 1.0u"m^2"

"""
    layer_leaf_areas(buffers, layer)

The areas of a layer's leaves, as `(; exchange_fraction, leaf_area, aerodynamic_area)`.

`exchange_fraction` is the share of longwave radiation the layer stops. `leaf_area` is the
two-sided area that exchanges radiation, from that share. `aerodynamic_area` is the two-sided
area that exchanges heat and vapor with the air, from the layer's plant area index.
"""
function layer_leaf_areas(buffers, layer)
    exchange_fraction = 1.0 - buffers.longwave.layer_transmission[layer]
    boundaries = buffers.shortwave.layer_plant_area_index_boundaries
    layer_plant_area_index = boundaries[layer + 1] - boundaries[layer]
    return (; exchange_fraction, leaf_area=2.0 * exchange_fraction * GROUND_AREA,
        aerodynamic_area=2.0 * layer_plant_area_index * GROUND_AREA)
end

"""
    CANOPY_TEMPERATURE_BOUNDS

The lowest and highest temperatures a canopy state can have: the soil's -81 °C floor and the 100 °C
ceiling NicheMapR's DSUB.f puts on the surface, so no pass hands the soil air outside them. Outside
them [`evaluate_canopy!`](@ref) gives a NaN residual.
"""
const CANOPY_TEMPERATURE_BOUNDS = (u"K"(-81.0u"°C"), u"K"(100.0u"°C"))

"""
    layer_leaf_balance(buffers, model::MultilayerCanopy, layer, leaf_temperature,
        atmospheric_pressure, leaf_water_potential, dry_conductance)

A layer's leaf energy balance at `leaf_temperature`, as `(; balance, leaf_area)`.
"""
function layer_leaf_balance(buffers, model::MultilayerCanopy, layer, leaf_temperature,
    atmospheric_pressure, leaf_water_potential, dry_conductance,
)
    air = buffers.air_profile
    air_temperature = air.current_air_temperature[layer]
    (; leaf_area, aerodynamic_area) = layer_leaf_areas(buffers, layer)
    balance = leaf_heat_balance(leaf_temperature, buffers.leaf.absorbed_radiation[layer], air_temperature, air.current_vapor_density[layer],
        buffers.wind.wind_speed[layer], atmospheric_pressure, model.leaf_parameters.leaf_emissivity, dry_conductance,
        leaf_water_potential, buffers.leaf.leaf_body, leaf_area, model.leaf_convection_model; aerodynamic_area,
        wet_fraction=wet_canopy_fraction(model, buffers, layer))
    return (; balance, leaf_area)
end

# The relative humidity of the air the solver has in `layer`
function layer_relative_humidity(air_profile, layer, atmospheric_pressure, vapour_pressure_equation)
    saturation_vapor_density = wet_air_properties(air_profile.current_air_temperature[layer], 1.0, atmospheric_pressure;
        vapour_pressure_equation).vapour_density
    return clamp(air_profile.current_vapor_density[layer] / saturation_vapor_density, 0.0, 1.0)
end

# A value inside its bounds, with NaN from a failed step at the lower bound
clamp_into_bounds(value, lower_bound, upper_bound=typemax(value)) =
    isnan(value) ? lower_bound : clamp(value, lower_bound, upper_bound)

"""
    evaluate_canopy!(residual, inverse_obukhov_length, ground_temperature, buffers, model,
        boundary_layer_model, inputs::CanopyEnergyBalanceInputs, hour_conditions; site, vapour_pressure_equation)

Measures how far the canopy in `buffers`, with this `inverse_obukhov_length` and
`ground_temperature`, is from solved. The hour is solved when every value written to `residual`
(see [`allocate_canopy_residual`](@ref)), and the ground temperature residual, are close to zero.
The ground temperature residual needs the soil, so the solver computes it.
`hour_conditions` comes from [`canopy_hour_conditions`](@ref).

The wind, radiation, leaf fluxes and air profile are left in `buffers`.

Returns `(; longwave_result, canopy_top_air_temperature, canopy_top_relative_humidity,
canopy_top_sensible_heat_flux, ground_sensible_heat_flux, ground_latent_heat_flux, ground_air, friction_velocity,
inverse_obukhov_length)`. The heat fluxes are upwards, out of the canopy top and out of the ground. `ground_air` is the
[`GroundAirExchange`](@ref) the soil uses.
"""
function evaluate_canopy!(residual, inverse_obukhov_length, ground_temperature, buffers, model::MultilayerCanopy, boundary_layer_model,
    inputs::CanopyEnergyBalanceInputs, hour_conditions; site, vapour_pressure_equation,
)
    (; environment_instant, leaf_water_potential) = inputs
    (; atmospheric_pressure, reference_temperature, reference_humidity) = environment_instant
    (; incoming_longwave, dry_conductance, stability_limits) = hour_conditions
    (; leaf_temperature, sensible_heat_flux, evaporation_mass_flux, wet_surface_evaporation_mass_flux, absorbed_radiation,
        net_balance) = buffers.leaf
    air = buffers.air_profile
    (; absorbed_shortwave) = buffers.shortwave
    (; absorbed_longwave) = buffers.longwave
    n_layers = length(leaf_temperature)

    # A canopy out of bounds, or with a NaN stability, is evaluated at the bounds and at neutral, and its residual is NaN
    lowest_temperature, highest_temperature = CANOPY_TEMPERATURE_BOUNDS
    in_bounds = !isnan(inverse_obukhov_length) && lowest_temperature <= ground_temperature <= highest_temperature
    ground_temperature = clamp_into_bounds(ground_temperature, lowest_temperature, highest_temperature)
    for i in 1:n_layers
        in_bounds &= lowest_temperature <= leaf_temperature[i] <= highest_temperature &&
            lowest_temperature <= air.current_air_temperature[i] <= highest_temperature &&
            !isnan(air.current_vapor_density[i])
        leaf_temperature[i] = clamp_into_bounds(leaf_temperature[i], lowest_temperature, highest_temperature)
        air.current_air_temperature[i] = clamp_into_bounds(air.current_air_temperature[i], lowest_temperature, highest_temperature)
        air.current_vapor_density[i] = clamp_into_bounds(air.current_vapor_density[i], zero(air.current_vapor_density[i]))
    end

    wind = canopy_wind_profile!(buffers, model, boundary_layer_model;
        environment_instant, canopy_source_temperature=leaf_temperature[1], vapour_pressure_equation,
        inverse_obukhov_length=isnan(inverse_obukhov_length) ? zero(inverse_obukhov_length) : inverse_obukhov_length)
    wind_speed = buffers.wind.wind_speed
    (; ground_roughness_length) = environment_instant
    enhancement = canopy_top_diffusivity_enhancement(model.roughness_sublayer; model.canopy_height,
        plant_area_index=sum(model.plant_area_index), ground_roughness_length,
        boundary_layer_model.karman_constant, wind.canopy_top_wind_speed,
        kinematic_viscosity=dry_air_properties(reference_temperature, atmospheric_pressure).kinematic_viscosity)

    # The ground exchanges with the lowest layer. The air profile, the canopy top and the soil all
    # use this one exchange, with conductances at the soil surface temperature.
    lowest_air_temperature = air.current_air_temperature[n_layers]
    # Turbulent mixing from the lowest layer, then the air on the ground surface
    (; ground_turbulence_model, ground_sublayer_model) = model.air_profile_model
    turbulence = ground_turbulence(ground_turbulence_model, air, model.air_profile_model, boundary_layer_model;
        friction_velocity=wind.friction_velocity, inverse_obukhov_length=wind.inverse_obukhov_length, canopy_top_enhancement=enhancement,
        plant_area_index=sum(model.plant_area_index), lowest_wind_speed=wind_speed[n_layers],
        lowest_layer_height=buffers.wind.ground_layer_height, lowest_air_temperature, ground_temperature, ground_roughness_length)
    sublayer_resistance = ground_sublayer_resistance(ground_sublayer_model; friction_velocity=turbulence.friction_velocity,
        ground_roughness_length, lowest_air_temperature, ground_temperature, atmospheric_pressure)
    turbulent_resistance = turbulence.resistance
    # Fixed from the reference and ground temperatures, not the unknown canopy air, which keeps the canopy-top balance linear
    volumetric_heat_capacity = calc_air_volumetric_heat_capacity((reference_temperature + ground_temperature) / 2)
    # Unclamped, so the ground's evaporation is against the lowest layer's actual vapor density
    lowest_saturation = wet_air_properties(lowest_air_temperature, 1.0, atmospheric_pressure; vapour_pressure_equation).vapour_density
    ground_air = GroundAirExchange(; air_temperature=lowest_air_temperature,
        air_relative_humidity=uconvert(NoUnits, air.current_vapor_density[n_layers] / lowest_saturation),
        wind_speed=wind_speed[n_layers], height=buffers.wind.ground_layer_height,
        heat_conductance=uconvert(u"W/m^2/K", volumetric_heat_capacity / (turbulent_resistance + sublayer_resistance.heat)),
        vapor_conductance=uconvert(u"m/s", 1 / (turbulent_resistance + sublayer_resistance.vapor)))

    # What the ground sees of the canopy, and what the canopy sees of the ground
    ground_longwave = ground_longwave_conditions(buffers, model; leaf_temperature, incoming_longwave)
    conditions = GroundConditions(; direct_shortwave=hour_conditions.ground_direct_shortwave,
        diffuse_shortwave=hour_conditions.ground_diffuse_shortwave, sun_elevation_sine=cos(inputs.zenith_angle),
        ground_longwave.downward_longwave, ground_longwave.longwave_return_fraction, exposed_fraction=1.0,
        atmospheric_pressure, vapour_pressure_equation, air=ground_air)
    ground = ground_surface(inputs.ground, conditions, ground_temperature)
    longwave_result = canopy_longwave!(buffers, model;
        leaf_temperature, ground, incoming_longwave)

    for i in 1:n_layers
        air_temperature = air.current_air_temperature[i]
        (; exchange_fraction) = layer_leaf_areas(buffers, i)
        if iszero(exchange_fraction)
            sensible_heat_flux[i] = zero(sensible_heat_flux[i])
            evaporation_mass_flux[i] = zero(evaporation_mass_flux[i])
            wet_surface_evaporation_mass_flux[i] = zero(wet_surface_evaporation_mass_flux[i])
            absorbed_radiation[i] = zero(absorbed_radiation[i])
            net_balance[i] = zero(net_balance[i])
            residual.leaf_balance[i] = zero(residual.leaf_balance[i])
            residual.leafless_temperature_difference[i] = leaf_temperature[i] - air_temperature
            continue
        end
        # absorbed_shortwave/absorbed_longwave are per unit ground area
        absorbed_radiation[i] = (absorbed_shortwave[i] + absorbed_longwave[i]) / (2.0 * exchange_fraction)
        (; balance, leaf_area) = layer_leaf_balance(buffers, model, i, leaf_temperature[i],
            atmospheric_pressure, leaf_water_potential, dry_conductance)
        sensible_heat_flux[i] = balance.convection.convection_flow / GROUND_AREA
        evaporation_mass_flux[i] = balance.evaporation.transpiration_mass_flow / GROUND_AREA
        wet_surface_evaporation_mass_flux[i] = balance.evaporation.wet_surface_mass_flow / GROUND_AREA
        net_balance[i] = balance.net_heat_flow
        residual.leaf_balance[i] = balance.net_heat_flow / leaf_area
        residual.leafless_temperature_difference[i] = zero(residual.leafless_temperature_difference[i])
    end

    reference_vapor_density = wet_air_properties(reference_temperature, reference_humidity, atmospheric_pressure;
        vapour_pressure_equation).vapour_density
    initial_top_vapor_density = wet_air_properties(hour_conditions.canopy_top_air_temperature, hour_conditions.canopy_top_relative_humidity,
        atmospheric_pressure; vapour_pressure_equation).vapour_density

    ground_vapor_density = ground.vapor_density
    ground_resistance = (; heat=turbulent_resistance + sublayer_resistance.heat,
        vapor=turbulent_resistance + sublayer_resistance.vapor)
    ground_sensible_heat_flux = ground_air.heat_conductance * (ground.temperature - lowest_air_temperature)
    ground_vapor_flux = ground_air.vapor_conductance * (ground_vapor_density - air.current_vapor_density[n_layers])
    ground_latent_heat_flux = uconvert(u"W/m^2", ground_vapor_flux * enthalpy_of_vaporisation(ground.temperature))

    # Everything the leaves and the ground put into the canopy air leaves through the top
    boundary = canopy_top_flux_boundary(boundary_layer_model, model.canopy_height, buffers.wind.displacement_height,
        last(buffers.wind.above_canopy_profile.heights), wind.friction_velocity, wind.inverse_obukhov_length,
        sum(sensible_heat_flux) + ground_sensible_heat_flux, sum(evaporation_mass_flux) + ground_vapor_flux, volumetric_heat_capacity,
        reference_temperature, reference_vapor_density, hour_conditions.canopy_top_air_temperature, initial_top_vapor_density;
        enhancement)
    in_bounds &= lowest_temperature <= boundary.top_temperature <= highest_temperature &&
        boundary.top_vapor_density >= zero(boundary.top_vapor_density)
    canopy_top_air_temperature = clamp(boundary.top_temperature, lowest_temperature, highest_temperature)
    # The air profile takes vapor density, not relative humidity: humidity capped at 100%
    # would lose any extra vapor from the water balance
    canopy_top_vapor_density = max(boundary.top_vapor_density, zero(boundary.top_vapor_density))
    top_saturation = wet_air_properties(canopy_top_air_temperature, 1.0, atmospheric_pressure;
        vapour_pressure_equation).vapour_density
    canopy_top_relative_humidity = clamp(canopy_top_vapor_density / top_saturation, 0.0, 1.0)

    air_forcing = CanopyAirProfileForcing(; friction_velocity=wind.friction_velocity,
        inverse_obukhov_length=wind.inverse_obukhov_length, canopy_top_enhancement=enhancement, canopy_top_air_temperature,
        canopy_top_vapor_density,
        ground_temperature=ground.temperature, ground_vapor_density, ground_resistance, air_volumetric_heat_capacity=volumetric_heat_capacity,
        sensible_heat_flux, evaporation_mass_flux)
    canopy_heat_vapor_transport!(air, model.air_profile_model, boundary_layer_model, air_forcing)

    for i in 1:n_layers
        residual.air_temperature[i] = air.current_air_temperature[i] - air.air_temperature[i]
        residual.vapor_density[i] = air.current_vapor_density[i] - air.vapor_density[i]
    end
    # The stability the whole canopy's sensible flux through its top implies; the Obukhov
    # relation takes the downward flux
    obukhov_coefficient = volumetric_heat_capacity * reference_temperature / (boundary_layer_model.karman_constant * g_n)
    inverse_obukhov_length_update = limit_inverse_obukhov_length(stability_from_fluxes(InverseObukhovLength(), obukhov_coefficient,
        wind.friction_velocity, -boundary.sensible_flux), stability_limits)
    residual.inverse_obukhov_length[] = wind.inverse_obukhov_length - inverse_obukhov_length_update
    in_bounds || invalidate_canopy_residual!(residual)

    return (; longwave_result, canopy_top_air_temperature, canopy_top_relative_humidity,
        canopy_top_sensible_heat_flux=boundary.sensible_flux, ground_sensible_heat_flux, ground_latent_heat_flux, ground_air,
        friction_velocity=wind.friction_velocity, inverse_obukhov_length=wind.inverse_obukhov_length)
end

# The canopy-top inverse Obukhov lengths the boundary layer model's `stability_limit` allows
canopy_stability_limits(buffers, boundary_layer_model) = inverse_obukhov_length_limits(boundary_layer_model.stability_limit,
    boundary_layer_model,
    last(buffers.wind.above_canopy_profile.heights) - buffers.wind.displacement_height, buffers.wind.roughness_length)
