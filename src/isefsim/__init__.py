"""Minimal per-row single-axis tracker simulator on rolling terrain.

Conventions (pvlib's, used everywhere): horizontal N-S tracker axes (axis_azimuth = 180), rotation positive = facing
west, row position `u` in metres measured toward the **west**, height `z` in metres, cross-axis slope positive when the
east side is higher. Lengths in metres, angles in degrees, irradiance in W/m², energy in Wh/m² of collector.
"""
