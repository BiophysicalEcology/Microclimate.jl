"""
    AbstractBoundaryLayerModel

Supertype for wind/temperature/humidity vertical profile models. [`MoninObukhov`](@ref)
is the only implementation.
"""
abstract type AbstractBoundaryLayerModel end

"""
    allocate_profile(boundary_layer_model, heights)

Allocate the per-variant scratch buffer needed by `atmospheric_surface_profile!`
(height arrays, output profile vectors, solver warm-starts).
"""
function allocate_profile end

"""
    atmospheric_surface_profile(boundary_layer_model; heights, roughness_length, environment_instant, surface_temperature, vapour_pressure_equation)

Compute vertical profiles of wind speed, air temperature, and relative
humidity above the surface. Variants supply the stability formulation.
Allocates the output buffer internally.
"""
function atmospheric_surface_profile end

"""
    atmospheric_surface_profile!(boundary_layer_model, buffers; roughness_length, environment_instant, surface_temperature, vapour_pressure_equation)

In-place version of `atmospheric_surface_profile` that writes into
pre-allocated buffers.
"""
function atmospheric_surface_profile! end

"""
    surface_fluxes(boundary_layer_model; surface_temperature, air_temperature, wind_speed, zenith_angle, roughness_length, reference_height, atmospheric_pressure, obukhov_length_prev=nothing)

Surface-layer convective heat flux, heat transfer coefficient and friction velocity. Variants
apply whichever atmospheric-stability parameterisation they use. Returns
`(; convective_heat_flux, heat_transfer_coefficient, friction_velocity, temperature_difference)`.
"""
function surface_fluxes end

"""
    init_surface_fluxes!(boundary_layer_model, buffers, forcing, roughness_length, heights, soil_temperatures, i)

Refresh any internal state the model needs for `surface_fluxes` on the
upcoming hour `i`. Default no-op for models that don't carry warm-start state.
"""
init_surface_fluxes!(::AbstractBoundaryLayerModel, args...) = nothing
