using Microclimate, Test
using Microclimate: MINMAX_FORCING_MODEL, DielForcing, evaluate!, forcing_inputs

ndays = 3
solar = (hour_solar_noon = fill(12.0, ndays), hour_angle_sunrise = fill(6.0, ndays))
spec = MINMAX_FORCING_MODEL.cloud_cover
values = (cloud_cover_mean = fill(0.5, ndays), cloud_cover_max = fill(0.8, ndays),
          cloud_cover_min = fill(0.2, ndays))
forcing = DielForcing(spec.curve, map(n -> getproperty(values, n), forcing_inputs(spec)))
out = zeros(24ndays)
run!(out, forcing, solar) = evaluate!(out, forcing, solar, true)
run!(out, forcing, solar)
@test (@allocated run!(out, forcing, solar)) == 0
@test out[1] == 0.5
@test extrema(out) == (0.2, 0.8)
