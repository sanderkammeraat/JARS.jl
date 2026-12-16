using JARS

base_path = "/Users/kammeraat/pf_1.2/"


ap, rp, sp = JIO.auto_analysis_dir(base_path, "sa_raw_data.h5",support_raw_data_file_name_pattern= "ra2_raw_data.h5")


sp[1]


file = JIO.load_file(sp[1])


x = JIO.extract_frame_data(file["frames"], length(file["frames"]["particles"]), "x", type=1)

D = ones(4,4)

Dshift = D + 1e-8I

Dshift[1,1]