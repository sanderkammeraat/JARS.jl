
using JARS
using GLMakie
using Observables

@views function make_movie(raw_data_file,save_path)
    save_tax = raw_data_file["integration_info"]["save_tax"]


    L = raw_data_file["system"]["sizes"][1]
    frame_numbers = 1:100:length(save_tax)

    f1 = frame_numbers[1]

    frames = raw_data_file["frames"]

    t = Observable(0.)

    x = Observable(JIO.extract_frame_data(frames, f1, "x")) 
    y = Observable(JIO.extract_frame_data(frames, f1, "y")) 

    # vx = Observable(JIO.extract_frame_data(frames, 1, "vx")) 
    # vy = Observable(JIO.extract_frame_data(frames, 1, "vy")) 

    # px = Observable(JIO.extract_frame_data(frames, 1, "px")) 
    # py = Observable(JIO.extract_frame_data(frames, 1, "py")) 
    # type = Observable(JIO.extract_frame_data(frames, 1, "type")) 

    R = Observable(JIO.extract_frame_data(frames, 1, "R")) 
    
    #Setup figure
    f = Figure(size=(800,800))#Figure(size=(2000,2000));
    ax = Axis(f[1,1], aspect=DataAspect(),title = @lift("t = $(round($t, digits = 1))"), xlabel="x", ylabel="y");

    Label(f[2,1],save_path, tellwidth=false, halign=:left, word_wrap = true)


    # #disks
    # c = type
    # 

    # #directors
    # cp = @lift( angle.($px+1im*$py) )


    # #arrows!(ax, x,y, px,py , color=cp,  colormap=:hsv,colorrange=(-pi,pi))

    # #velocity vectors
    # cv = @lift( angle.($vx+1im*$vy) )

    # vp_x = @lift( cos.($cp-$cv))

    # vp_y = @lift( sin.($cp-$cv) )

    #arrows!(ax, x,y, vx,vy , color=cv,  colormap=:hsv,colorrange=(-pi,pi))

    c = JIO.extract_frame_data(frames, f1, "x")



    s = @lift( 2. *$R)
    scatter!(ax,x,y, color=c, markersize =s,marker = Circle, markerspace=:data, strokecolor=:black, strokewidth=1, colormap=:prism)


    display(f)
    save_path = mkpath(save_path)
    record(f,save_path, frame_numbers; visible=false, fps=60, crf=28) do i 

        t[] = save_tax[i]
        #tplot[]=push!(tplot[], frames[stri]["t"] )

        

        x[] = JIO.extract_frame_data(frames, i, "x")
        y[] = JIO.extract_frame_data(frames, i, "y")

        # vx[] = JIO.extract_frame_data(frames, i, "vx")
        # vy[] = JIO.extract_frame_data(frames, i, "vy")

        # px[] = JIO.extract_frame_data(frames, i, "px")
        # py[] = JIO.extract_frame_data(frames, i, "py")

        
    end
    close(raw_data_file)
end

base_folder = "/Users/kammeraat/mounting/alicedata1_kammeraatsc1/jamming/production/pf_sweep/simdata"

mp, rp, sp = JIO.auto_movie_dir(base_folder, "sa_raw_data.h5", mimic_target_dir_name = "mixing_movies")

using ProgressMeter
@showprogress dt=1 showspeed=true for i in eachindex(mp)
    raw_data_file = JIO.load_file(rp[i]);
    make_movie(raw_data_file, mp[i])
end
