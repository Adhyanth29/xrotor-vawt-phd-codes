# create_gifs.py - assemble a sequence of PNG frames into an animated GIF with imageio.
# Reads  O:/ALM-OpenFOAM/Adhyanth_cases/Xrotor_P0_lowerP10_0D_4D_8D/figures/Front_rotor_<i>.png, i = 14..48
# (frames exported beforehand, e.g. by a MATLAB/ParaView plotting script, for the X-Rotor case with upper
# blades at 0 deg pitch and lower blades at +10 deg pitch) and writes Front_rotor.gif in the same folder.
# The commented-out lines are an older use for WESC 2023 conference GIFs of X-Rotor pitch +/-10 deg cases.
# NOTE: hard-coded absolute paths on a Windows network drive (O:) and a OneDrive folder; edit before use.
# Run: python create_gifs.py (needs the imageio package).
import imageio as iio
frames = []  # list of image arrays for the GIF that is actually written
frames10 = []  # unused (old WESC 2023 pitch +10 deg GIF)
frames_10 = []  # unused (old WESC 2023 pitch -10 deg GIF)
# Loop over frame indices 14..48 (range end is exclusive); one PNG per frame.
for i in range(14,49):
    # j = i-14
    # loc = format(i/2,".2f")
    image = iio.imread(f"O:/ALM-OpenFOAM/Adhyanth_cases/Xrotor_P0_lowerP10_0D_4D_8D/figures/Front_rotor_{i}.png")
    frames.append(image)
    # image = imageio.imread("C:/Users/adhyanthgiriaj/OneDrive - Delft University of Technology/PhD Content/Conferences/WESC 2023/Figures/XROTOR_pitch10_XD" + str(loc) + ".png")
    # frames10.append(image)
    # image = imageio.imread("C:/Users/adhyanthgiriaj/OneDrive - Delft University of Technology/PhD Content/Conferences/WESC 2023/Figures/XROTOR_pitch-10_XD" + str(loc) + ".png")
    # frames_10.append(image)
    
iio.mimsave(f"O:/ALM-OpenFOAM/Adhyanth_cases/Xrotor_P0_lowerP10_0D_4D_8D/figures/Front_rotor.gif", frames)
# imageio.mimsave("C:/Users/adhyanthgiriaj/OneDrive - Delft University of Technology/PhD Content/Conferences/WESC 2023/Figures/XROTOR_pitch10.gif", frames10)
# imageio.mimsave("C:/Users/adhyanthgiriaj/OneDrive - Delft University of Technology/PhD Content/Conferences/WESC 2023/Figures/XROTOR_pitch-10.gif", frames_10)