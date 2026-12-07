
using JARS
using GLMakie
using Observables

@views function make_movie(raw_data_file,save_path)
    save_tax = raw_data_file["integration_info"]["save_tax"]


    Nf=200
    Np=5

    frame_numbers = length(save_tax)-Nf:1:length(save_tax)

    f1 = frame_numbers[1]

    frames = raw_data_file["frames"]

    t = Observable(0.)

    
    
    m = Observable(1.)

    xf1 = JIO.extract_frame_data(frames, f1, "x")[1:Np]

    yf1 = JIO.extract_frame_data(frames, f1, "y")[1:Np]

    idf1 = JIO.extract_frame_data(frames, f1, "id")[1:Np]


    points = Observable([ Point2f(xf1[i]*0.0, yf1[i]*0.0) for i in 1:Np])

    c = Observable([ idf1[i] for i in 1:Np ]) 

    # vx = Observable(JIO.extract_frame_data(frames, f1, "vx")) 
    # vy = Observable(JIO.extract_frame_data(frames, f1, "vy")) 

    # px = Observable(JIO.extract_frame_data(frames, f1, "px")) 
    # py = Observable(JIO.extract_frame_data(frames, f1, "py")) 
    # type = Observable(JIO.extract_frame_data(frames, f1, "type")) 

    # R = Observable(JIO.extract_frame_data(frames, f1, "R")) 
    
    #Setup figure
    f = Figure(size=(1000,1000))#Figure(size=(2000,2000));
    ax = Axis(f[1,1], aspect=DataAspect(),title = @lift("t = $(round($t, digits = 1))"), xlabel="x", ylabel="y");




    Label(f[2,1],save_path, tellwidth=false, halign=:left, word_wrap = true)


    #disks
    scatter!(ax,points, color=c)
    

    display(f)
    save_path = mkpath(save_path)
    record(f,save_path, frame_numbers; visible=true, fps=60, crf=28) do i 

        t[] = save_tax[i]
        #tplot[]=push!(tplot[], frames[stri]["t"] )

        xf = JIO.extract_frame_data(frames, i, "x")[1:Np]

        dx = xf .- xf1

        yf = JIO.extract_frame_data(frames, i, "y")[1:Np]

        dy = yf .- yf1

        
        points[] = append!(points[],  [ Point2f(dx[i], dy[i]) for i in 1:Np ] ) 

        c[] = append!(c[], [ idf1[i] for i in 1:Np ])

        # vx[] = JIO.extract_frame_data(frames, i, "vx")
        # vy[] = JIO.extract_frame_data(frames, i, "vy")

        # px[] = JIO.extract_frame_data(frames, i, "px")
        # py[] = JIO.extract_frame_data(frames, i, "py")



        m[] = max(m[], maximum(abs, dx), maximum(abs, dy))
        lim = 1.05 * m[]          # 5 % margin
        limits!(ax, -lim, lim, -lim, lim)

        
    end
    close(raw_data_file)
end

base_folder = "/Users/kammeraat/mounting/alicedata1_kammeraatsc1/jamming/production/pf_sweep/simdata"

mp, rp, sp = JIO.auto_movie_dir(base_folder, "sa_raw_data.h5", mimic_target_dir_name = "trajectory_movies")

for i in eachindex(mp)
        raw_data_file = JIO.load_file(rp[i])
        make_movie(raw_data_file, mp[i])

end
