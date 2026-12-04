# HAWT.py - simple 3D line sketch of a three-bladed horizontal-axis wind turbine (tower, nacelle, blades),
# drafted for the HAWT vs VAWT illustration in the PhD thesis (A. Giri Ajay, TU Delft, 2026); the VAWT
# counterpart is drawn in VAWT_figure.m. Drawing units are arbitrary (tower 80, blades 40). Shows the figure;
# nothing is saved. Run: python HAWT.py
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

def draw_turbine(ax):
    # Draw tower
    tower_height = 80
    tower_radius = 1  # not used (line drawing only)
    ax.plot([0, 0], [0, 0], [0, tower_height], color='black', linewidth=2)

    # Draw nacelle (as a small horizontal cylinder)
    nacelle_length = 5
    nacelle_radius = 1  # not used (line drawing only)
    ax.plot([0, nacelle_length], [0, 0], [tower_height, tower_height], color='black', linewidth=2)

    # Draw blades
    blade_length = 40
    # Three blades at 0/120/240 deg drawn in the horizontal x-y plane from the hub (slightly raised tips)
    for angle in [0, 120, 240]:
        theta = np.radians(angle)
        x = blade_length * np.cos(theta)
        y = blade_length * np.sin(theta)
        ax.plot([0, x], [0, y], [tower_height, tower_height + 3], color='black', linewidth=1)

def main():
    fig = plt.figure(figsize=(6, 10))
    ax = fig.add_subplot(111, projection='3d')
    
    draw_turbine(ax)
    
    # Adjust view
    ax.set_xlim(-50, 50)
    ax.set_ylim(-50, 50)
    ax.set_zlim(0, 100)
    ax.set_box_aspect([1, 1, 2])  # Keep proportions
    
    ax.axis('off')
    plt.tight_layout()
    plt.show()

main()
