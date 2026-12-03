struct AtmosphericProfile{AT,WS,RH,CHF,FV}
    air_temperature::AT        # Matrix (nsteps × nheights)
    wind_speed::WS             # Matrix (nsteps × nheights)
    relative_humidity::RH      # Matrix (nsteps × nheights)
    convective_heat_flux::CHF  # Vector (nsteps)
    friction_velocity::FV      # Vector (nsteps)
end
function AtmosphericProfile(nsteps::Int, nheights::Int)
    AtmosphericProfile(
        Matrix{typeof(1.0u"K")}(undef, nsteps, nheights),
        Matrix{typeof(1.0u"m/s")}(undef, nsteps, nheights),
        Matrix{Float64}(undef, nsteps, nheights),
        Vector{typeof(1.0u"W/m^2")}(undef, nsteps),
        Vector{typeof(1.0u"m/s")}(undef, nsteps),
    )
end

"""
    CanopyOutput

Per-layer and per-hour canopy diagnostics. Zero-column/all-zero for
`NoCanopy` (mirrors `snow_temperature` being `(nsteps, 0)` for `NoSnow`).
"""
struct CanopyOutput{LT,AT,WS,RH,GAS,GAL,LAS,LAL,GTF,IT,DSW,USW,DLW,ULW,AR,NB,CSH,CLH,GSH,GLH,FV,OL,DH,CTAT,CTRH,LSW,LDW,LFR,LSD,LSF}
    leaf_temperature::LT              # nsteps × n_canopy_layers Matrix
    air_temperature::AT               # nsteps × n_canopy_layers Matrix (in-canopy, distinct from profile.air_temperature)
    wind_speed::WS                    # nsteps × n_canopy_layers Matrix (in-canopy)
    relative_humidity::RH             # nsteps × n_canopy_layers Matrix (in-canopy)
    ground_absorbed_shortwave::GAS    # nsteps Vector
    ground_absorbed_longwave::GAL     # nsteps Vector
    net_absorbed_shortwave::LAS # nsteps Vector
    net_absorbed_longwave::LAL  # nsteps Vector
    ground_throughfall::GTF           # nsteps Vector
    iterations::IT                    # nsteps Vector{Int}, canopy solver iteration count
    boundary_downward_shortwave::DSW  # nsteps × (n_canopy_layers+1) Matrix, canopy top -> ground
    boundary_upward_shortwave::USW    # nsteps × (n_canopy_layers+1) Matrix, canopy top -> ground
    boundary_downward_longwave::DLW   # nsteps × (n_canopy_layers+1) Matrix, canopy top -> ground
    boundary_upward_longwave::ULW     # nsteps × (n_canopy_layers+1) Matrix, canopy top -> ground
    absorbed_radiation::AR            # nsteps × n_canopy_layers Matrix, W/m^2 leaf area (leaf_heat_balance's own input)
    net_balance::NB                   # nsteps × n_canopy_layers Matrix, W, leaf_heat_balance's residual at the converged temperature
    canopy_sensible_heat_flux::CSH    # nsteps Vector, W/m^2 ground area, layers summed
    canopy_latent_heat_flux::CLH      # nsteps Vector, W/m^2 ground area, layers summed
    ground_sensible_heat_flux::GSH    # nsteps Vector, W/m^2, ground to lowest layer, upward-positive
    ground_latent_heat_flux::GLH      # nsteps Vector, W/m^2, ditto
    friction_velocity::FV             # nsteps Vector, solved above-canopy boundary state
    obukhov_length::OL                # nsteps Vector, ditto (Inf = neutral/stable)
    displacement_height::DH           # nsteps Vector, ditto
    canopy_top_air_temperature::CTAT  # nsteps Vector, ditto
    canopy_top_relative_humidity::CTRH # nsteps Vector, ditto
    leaf_surface_water::LSW           # nsteps × n_canopy_layers Matrix, kg/m^2 ground area (rain + dew, intercepted)
    leaf_dew::LDW                     # nsteps × n_canopy_layers Matrix, kg/m^2, dew formed this step
    leaf_frost::LFR                   # nsteps × n_canopy_layers Matrix, kg/m^2, frost formed this step
    leaf_standing_dew::LSD            # nsteps × n_canopy_layers Matrix, kg/m^2, standing balance (⊆ leaf_surface_water)
    leaf_standing_frost::LSF          # nsteps × n_canopy_layers Matrix, kg/m^2, standing balance (ice, not in leaf_surface_water)
end
function CanopyOutput(nsteps::Int, n_canopy_layers::Int)
    n_boundaries = n_canopy_layers == 0 ? 0 : n_canopy_layers + 1
    CanopyOutput(
        zeros(typeof(1.0u"K"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"K"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"m/s"), nsteps, n_canopy_layers),
        zeros(Float64, nsteps, n_canopy_layers),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"kg/m^2"), nsteps),
        zeros(Int, nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps, n_boundaries),
        zeros(typeof(1.0u"W/m^2"), nsteps, n_boundaries),
        zeros(typeof(1.0u"W/m^2"), nsteps, n_boundaries),
        zeros(typeof(1.0u"W/m^2"), nsteps, n_boundaries),
        zeros(typeof(1.0u"W/m^2"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"W"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"W/m^2"), nsteps),
        zeros(typeof(1.0u"m/s"), nsteps),
        zeros(typeof(1.0u"m"), nsteps),
        zeros(typeof(1.0u"m"), nsteps),
        zeros(typeof(1.0u"K"), nsteps),
        zeros(Float64, nsteps),
        zeros(typeof(1.0u"kg/m^2"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"kg/m^2"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"kg/m^2"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"kg/m^2"), nsteps, n_canopy_layers),
        zeros(typeof(1.0u"kg/m^2"), nsteps, n_canopy_layers),
    )
end

"""
    MicroResult

Hourly output of `solve`/`solve!`, one row per `(day, hour)` step. Key fields:

- `reference_temperature`, `reference_humidity`, `reference_wind_speed`,
  `global_radiation`, `cloud_cover` — above-ground weather at the reference
  height, as used to drive the run
- `sky_temperature` — effective longwave sky temperature
- `soil_temperature`, `soil_moisture`, `soil_water_potential`, `soil_humidity`,
  `soil_thermal_conductivity`, `soil_heat_capacity`, `soil_bulk_density` —
  per-depth soil state, matrices of `(nsteps, length(depths))`
- `ground_surface_water`, `runoff`, `ground_dew`, `ground_frost` — surface
  water balance
- `litter_water_content` — water per dry mass held by a [`WetLitter`](@ref) litter layer
- `snow_depth`, `snow_density`, `snow_temperature`, `snow_fall` — snow state
  (`snow_temperature` is `(nsteps, 0)` when `snow_model = NoSnow()`)
- `profile::AtmosphericProfile` — air temperature/wind/humidity at each of
  `MicroModel.atmosphere.heights`
- `upward_shortwave`, `upward_longwave` — radiation leaving the top of the surface: the
  canopy top under a canopy, else the ground
- `canopy::CanopyOutput` — per-layer canopy diagnostics (zero-column when
  `canopy_model = NoCanopy()`)
- `solar_radiation` — the underlying `SolarRadiation.jl` output `NamedTuple`
"""
@kwdef struct MicroResult{P,AT,WS,RH,CC,GS,DF,SkT,SoT,SM,SWP,SH,STC,SPH,SBD,SW,RO,SR,Pr,SF,SD,SDN,SNT,GHF,USW,ULW,CB,GDW,GFR,GSD,GSF,LWC}
    pressure::P
    reference_temperature::AT
    reference_wind_speed::WS
    reference_humidity::RH
    cloud_cover::CC
    global_radiation::GS
    diffuse_fraction::DF
    sky_temperature::SkT
    soil_temperature::SoT
    soil_moisture::SM
    soil_water_potential::SWP
    soil_humidity::SH
    soil_thermal_conductivity::STC
    soil_heat_capacity::SPH
    soil_bulk_density::SBD
    ground_surface_water::SW
    runoff::RO  # cumulative water above max_surface_pool removed as runoff, kg/m²
    solar_radiation::SR
    profile::Pr
    snow_fall::SF
    snow_depth::SD
    snow_density::SDN
    snow_temperature::SNT  # nsteps × n_snow matrix; size (nsteps, 0) when NoSnow
    ground_heat_flux::GHF  # nsteps Vector, W/m^2, Fourier's law between the top two soil nodes, downward-positive
    upward_shortwave::USW  # nsteps Vector, W/m^2, leaving the top of the surface
    upward_longwave::ULW   # nsteps Vector, W/m^2, leaving the top of the surface
    canopy::CB
    ground_dew::GDW            # nsteps Vector, kg/m^2, dew formed this step (⊆ ground_surface_water)
    ground_frost::GFR          # nsteps Vector, kg/m^2, frost formed this step
    ground_standing_dew::GSD   # nsteps Vector, kg/m^2, standing balance (⊆ ground_surface_water)
    ground_standing_frost::GSF # nsteps Vector, kg/m^2, standing balance (ice, not in ground_surface_water)
    litter_water_content::LWC  # nsteps Vector, water per dry mass held by the litter (zero without WetLitter)
end
function MicroResult(nsteps::Int, num_nodes::Int, nheights::Int, solar_radiation::NamedTuple, n_snow::Int=0, n_canopy_layers::Int=0)
    return MicroResult(;
        pressure = Array{typeof(1.0u"Pa")}(undef, nsteps),
        reference_temperature = Array{typeof(1.0u"K")}(undef, nsteps),
        reference_wind_speed = Array{typeof(1.0u"m/s")}(undef, nsteps),
        reference_humidity = Array{Float64}(undef, nsteps),
        cloud_cover = Array{Float64}(undef, nsteps),
        global_radiation = Array{typeof(1.0u"W/m^2")}(undef, nsteps),
        diffuse_fraction = Array{Float64}(undef, nsteps),
        sky_temperature = Array{typeof(1.0u"K")}(undef, nsteps),
        soil_temperature = zeros(typeof(1.0u"K"), nsteps, num_nodes),
        soil_moisture = zeros(Float64, nsteps, num_nodes),
        soil_water_potential = zeros(typeof(1.0u"J/kg"), nsteps, num_nodes),
        soil_humidity = zeros(Float64, nsteps, num_nodes),
        soil_thermal_conductivity = Array{typeof(1.0u"W/m/K")}(undef, nsteps, num_nodes),
        soil_heat_capacity = Array{typeof(1.0u"J/kg/K")}(undef, nsteps, num_nodes),
        soil_bulk_density = Array{typeof(1.0u"kg/m^3")}(undef, nsteps, num_nodes),
        ground_surface_water = Array{typeof(1.0u"kg/m^2")}(undef, nsteps),
        runoff = Array{typeof(1.0u"kg/m^2")}(undef, nsteps),
        solar_radiation = solar_radiation,
        profile = AtmosphericProfile(nsteps, nheights),
        snow_fall = zeros(typeof(1.0u"cm/hr"), nsteps),
        snow_depth = zeros(typeof(1.0u"cm"), nsteps),
        snow_density = zeros(typeof(1.0u"g/cm^3"), nsteps),
        snow_temperature = zeros(typeof(1.0u"K"), nsteps, n_snow),
        ground_heat_flux = zeros(typeof(1.0u"W/m^2"), nsteps),
        upward_shortwave = zeros(typeof(1.0u"W/m^2"), nsteps),
        upward_longwave = zeros(typeof(1.0u"W/m^2"), nsteps),
        canopy = CanopyOutput(nsteps, n_canopy_layers),
        ground_dew = zeros(typeof(1.0u"kg/m^2"), nsteps),
        ground_frost = zeros(typeof(1.0u"kg/m^2"), nsteps),
        ground_standing_dew = zeros(typeof(1.0u"kg/m^2"), nsteps),
        ground_standing_frost = zeros(typeof(1.0u"kg/m^2"), nsteps),
        litter_water_content = zeros(Float64, nsteps),
    )
end

Base.show(io::IO, ::MicroResult) = print(io, "MicroResult")
