using Test
using LegendDSP
using RadiationDetectorSignals
using RadiationDetectorDSP
using Unitful
using IntervalSets

function make_rise_waveforms()
    t = (0:8191) .* 16.0u"ns"
    signal = fill(1000.0, length(t))
    signal[3001:3125] .= range(1000.0, 11000.0; length=125)
    signal[3126:end] .= 11000.0 .* exp.(-((1:length(t)-3125) ./ (500e3 / 16))) .+ 1000.0
    ArrayOfRDWaveforms([RDWaveform(t, signal)])
end

function make_pulse_waveforms()
    t = (0:255) .* 16.0u"ns"
    signal = zeros(Float64, length(t))
    signal[101:110] .= 10.0
    ArrayOfRDWaveforms([RDWaveform(t, signal)])
end

@testset "dsp_routines" begin
    wvfs_rise = make_rise_waveforms()
    t0 = get_t0(wvfs_rise, 4.0; mintot=1500u"ns")[1]
    t50 = get_threshold(wvfs_rise, [0.5 * maximum(first(wvfs_rise).signal)]; mintot=1000u"ns")[1]
    @test 45u"µs" < t0 < 51u"µs"
    @test t0 < t50

    wvfs_pulse = make_pulse_waveforms()
    bl = 0u"ns" .. 80u"ns"
    trigs = get_triggers(wvfs_pulse, 5.0, bl; mintot=32u"ns")
    trigs_rev = get_triggers_reversed(wvfs_pulse, 5.0, bl; mintot=32u"ns")
    @test trigs.n == [1]
    @test trigs_rev.n == [1]
    @test trigs.intersect[1] < trigs_rev.intersect[1]

    # t10 backward from t50 ignores a noise spike above 10 % before the rise (ramp from sample 3001 to 3125)
    spiked = ArrayOfRDWaveforms([RDWaveform(first(wvfs_rise).time, copy(first(wvfs_rise).signal))])
    spiked[1].signal[1001:1010] .= 3000.0
    wvfs_bl = ArrayOfRDWaveforms([RDWaveform(w.time, w.signal .- 1000.0) for w in spiked])
    t10_fwd = get_threshold(wvfs_bl, [1000.0]; mintot=32u"ns")[1]
    t50_bl = get_threshold(wvfs_bl, [5000.0]; mintot=32u"ns")
    t10_bwd = get_threshold_reversed(wvfs_bl, [1000.0], t50_bl; mintot=32u"ns")[1]
    @test t10_fwd < 17u"µs"
    @test 48u"µs" < t10_bwd < t50_bl[1]
    @test get_threshold_reversed(wvfs_bl, [1000.0], [0.0u"µs"]; mintot=32u"ns") == [0.0u"µs"]
    @test get_threshold_reversed(wvfs_bl, [1000.0], [0.02u"µs"]; mintot=32u"ns") == [0.0u"µs"]

    # second pulse, two steps 6 µs apart: the larger step is the main pulse, a linear rise after it is not a second pulse
    t = (0:2047) .* 16.0u"ns"
    step1 = [i > 1000 ? 100.0 : 0.0 for i in eachindex(t)]
    step2 = step1 .+ [i > 1375 ? 50.0 : 0.0 for i in eachindex(t)]
    slow = step1 .+ [clamp(0.1 * (i - 1000), 0.0, 60.0) for i in eachindex(t)]
    sp = get_second_pulse(TrapezoidalChargeFilter(1u"µs", 0u"µs").(ArrayOfRDWaveforms([RDWaveform(t, step2), RDWaveform(t, reverse(150.0 .- step2)), RDWaveform(t, slow)])))
    @test isapprox(sp.height[1:2], [50.0, 50.0]; rtol=1e-3)
    @test isapprox(sp.dt[1:2], [6.0, -6.0]u"µs"; atol=0.05u"µs")
    @test sp.height[3] < 1.0

    # a rise to full height within one sample: t10 lies in the same sample interval as t50
    wvfs_step = ArrayOfRDWaveforms([RDWaveform(t, step1)])
    t50_step = get_threshold(wvfs_step, [50.0]; mintot=32u"ns")
    @test t50_step[1] - 16u"ns" < get_threshold_reversed(wvfs_step, [10.0], t50_step; mintot=32u"ns")[1] < t50_step[1]

    flat = ArrayOfRDWaveforms([RDWaveform((0:127) .* 16.0u"ns", fill(1.0, 128))])
    qdrift = get_qdrift(wvfs_rise, [45.0u"µs"], 1.0u"µs":0.1u"µs":2.0u"µs")
    @test length(qdrift) == 1
    @test isfinite(ustrip(qdrift[1]))
end