"""Drilling cost and cementing volumes (Bourgoyne et al., *Applied Drilling
Engineering*, introduction and cementing chapters).
"""
from __future__ import annotations


def cost_per_foot(bit_cost: float, rig_cost_per_hr: float, rotating_hr: float, connection_hr: float,
                  trip_hr: float, footage_ft: float) -> float:
    """Drilling cost per foot, Cf = [Cb + Cr (tb + tc + tt)] / ΔD."""
    return (bit_cost + rig_cost_per_hr * (rotating_hr + connection_hr + trip_hr)) / footage_ft


def trip_time_estimate(depth_ft: float, stand_length_ft: float = 93.0, minutes_per_stand: float = 2.0) -> float:
    """Round-trip time estimate, hours (out and in)."""
    return 2.0 * depth_ft / stand_length_ft * minutes_per_stand / 60.0


def cement_volume(hole_diameter_in: float, casing_od_in: float, casing_id_in: float, annular_length_ft: float,
                  shoe_track_ft: float = 80.0, excess: float = 0.3, slurry_yield_ft3_sk: float = 1.18,
                  open_hole_rathole_ft: float = 0.0) -> dict:
    """Primary-cement slurry volume and sacks.

    Annulus (with excess) + shoe track inside the casing + rathole.

    Args:
        hole_diameter_in: bit or caliper hole size, in.
        casing_od_in: casing outside diameter, in.
        casing_id_in: casing inside diameter, in.
        annular_length_ft: length of cemented annulus, ft.
        shoe_track_ft: cement left inside the casing above the shoe, ft.
        excess: open-hole excess fraction.
        slurry_yield_ft3_sk: slurry yield, ft³ per sack.
        open_hole_rathole_ft: rathole below the shoe, ft.

    Returns:
        volumes in bbl and ft³, and number of sacks.
    """
    ann = (hole_diameter_in**2 - casing_od_in**2) / 1029.4 * annular_length_ft * (1.0 + excess)
    shoe = casing_id_in**2 / 1029.4 * shoe_track_ft
    rat = hole_diameter_in**2 / 1029.4 * open_hole_rathole_ft * (1.0 + excess)
    total = ann + shoe + rat
    return {"annulus_bbl": ann, "shoe_track_bbl": shoe, "rathole_bbl": rat, "total_bbl": total,
            "total_ft3": total * 5.6146, "sacks": total * 5.6146 / slurry_yield_ft3_sk}


def displacement_volume(casing_id_in: float, depth_to_float_collar_ft: float) -> float:
    """Displacement volume to bump the plug, bbl."""
    return casing_id_in**2 / 1029.4 * depth_to_float_collar_ft
