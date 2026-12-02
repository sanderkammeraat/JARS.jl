


using JARS

function read_frame(file, path, wanted::Symbol...)
    info = file[dirname(path) * "_colnames"]
    names = Symbol.(read(info))
    isint = read_attribute(info, "integer") .== 1
    d = file[path]
    data = isempty(wanted) ? read(d) : nothing    
    wanted = isempty(wanted) ? Tuple(names) : wanted
    cols = map(wanted) do name
        j = findfirst(==(name), names)
        j === nothing && error("JAMS: column $name not in $path; available: $(join(names, ", "))")
        c = data === nothing ? d[:, j] : data[:, j]
        isint[j] ? Int.(c) : c
    end
    close(d)
    if length(cols)==1
        return cols[1]
    else
    return NamedTuple{wanted}(cols)
    end
end

file = JIO.load_file("/Users/kammeraat/pf_0.2/simdata/seed_1/sa_raw_data.h5")

x = JIO.collect_over_frames("x",file)


x1 = read_frame(file,"/frames/particles/1",:xuw)

colnames = file["frames"]["particles_colnames"]

findfirst(colnames .== "px")



x1 = file["frames"]["particles"]["1"][:,1]
x = JIO.extract_frame_data(file["frames"], 1, "x")


file["frames"]["particles"]["1"][:1]
