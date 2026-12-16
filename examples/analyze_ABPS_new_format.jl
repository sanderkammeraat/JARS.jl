


using JARS


file = JIO.load_file("/Users/kammeraat/pf_0.88/simdata/seed_1/sa_raw_data.h5")


path = "/Users/kammeraat/mounting/alicedata1_kammeraatsc1/jamming/exploration/pf_sweep_d2_J0/pf_1.2/simdata/seed_1/sa_raw_data.h5"

path = "/Users/kammeraat/Downloads/sa_raw_data.h5"

file= JIO.load_file(path)


file2 = h5open(path)


file2["integration_info"]["save_tax"][:]
file2["system"]["sizes"][:]

path = "/Users/kammeraat/mounting/alicedata1_kammeraatsc1/jamming/production/pf_sweep/"
ap, rp, sp = JIO.auto_analysis_dir(path, "sa_raw_data.h5",support_raw_data_file_name_pattern= "ra_raw_data.h5")

#file_rx = JIO.load_file("/Users/kammeraat/pf_0.88/initial_relaxation//seed_1/rx_raw_data.h5")



t = file["integration_info"]["save_tax"]
save_tax = file["integration_info"]["save_tax"]
T = JIO.extract_trajectories_polar(file, type =1 ,start = div(2*length(save_tax),4))
T.t
Trx = JIO.extract_trajectories_polar(file_rx, type=1)

vrms = JOB.vrms(T.t, JIO.vel(T)...)

L = JOB.angular_momentum_2d(T.t, T.x, T.y, T.vx, T.vy)



T.x
Ls = file["system"]["sizes"]
Lx = Ls[1]
Ly = Ls[2]

Sq = JOB.structure_factor(Lx, Ly, T.x, T.y)

lagtime_range = unique(round.(Int64,logrange(1, length(T.t), 100)))


Ft = JOB.self_intermediate_scattering_function(2pi/2, T.t, T.x,T.y, lagtime_range = lagtime_range)





msd = JOB.MSD(T.t, T.x, T.y,  T.z, lagtime_range =lagtime_range)

msd2 = JOB.MSD(t[1:lagtime_range.step:end], T.x[:,1:lagtime_range.step:end], T.y[:,1:lagtime_range.step:end],  T.z[:,1:lagtime_range.step:end])

msd3 = JOB.MSD(t, T.x, T.y,  T.z)

msd["lagtime"]
 #,lagtime_range=1:10:length(t))

using GLMakie




begin
    f = Figure()

    ax = Axis(f[1,1], xscale=log10, yscale=log10)

    scatterlines!(ax, (msd3["lagtime"]), msd3["msd"])

    scatterlines!(ax, (msd["lagtime"]), msd["msd"])

    #scatterlines!(ax, (msd2["lagtime"]), msd2["msd"])
    

    display(f)

end




begin
    f = Figure()

    ax = Axis(f[1,1], xscale=log10)

    scatterlines!(ax, (Ft["lagtime"]), Ft["Ft"])
    ylims!(ax, 0, 1.1)
    xlims!(ax, low=Ft["lagtime"][2], high = Ft["lagtime"][end]*2)
    display(f)

end

begin
    f = Figure()

    ax = Axis(f[1,1])

    scatterlines!(ax, Sq["qrad"], Sq["Sqrad"])
    display(f)

end

begin
    f = Figure()

    ax = Axis(f[1,1])

    heatmap!(ax, Sq["qx"],Sq["qy"],log10.(Sq["Sq"]))
    display(f)

end


using GLMakie   

begin
    f = Figure()

    ax = Axis(f[1,1])

    scatterlines!(ax, vrms["t"], vrms["vrms"])
    display(f)

end

begin
    f = Figure()

    ax = Axis(f[1,1])

    scatterlines!(ax, L["t"], L["L"])

    display(mean(L["L"]))
    display(f)

end


P = JOB.participation_ratio(size(T.x, 1)*2, T.vx)


begin
    f = Figure()

    ax = Axis(f[1,1])

    scatterlines!(ax, P["nu"], P["P"])

    display(f)

end