#!/usr/bin/env python3
"""Short implicit-solvent MD for top-3 complexes (pose stability check).

Reuses scripts/mm_gbsa.py system building (Amber ff14SB + OpenFF Sage,
MMFF94 charges, GBSA-OBC2). LangevinMiddle 300 K, 2 fs with H-bond
constraints added to merged system, NoCutoff. Minimise 500 steps,
equilibrate 50 ps with protein heavy-atom restraint (k=1000 kJ/mol/nm^2),
then production with frames every 10 ps. Metrics: ligand heavy-atom RMSD
vs starting pose after aligning on protein CA within 10 A of ligand
(initial frame), ligand centroid drift, contact retention (protein
residues within 4.5 A of ligand in initial frame, fraction still within
4.5 A per frame).

This is a pose-stability sanity check only: 2 ns implicit-solvent MD does
not prove binding or function.

Usage: md.py timing | md.py run <name> <ns>
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.expanduser("~/workspace/longevity-screening")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, ROOT)
import mm_gbsa as mg  # noqa: E402

BASE = os.path.join(ROOT, "validation_top3")

COMPLEXES = {
    "ozanimod_ampk": dict(
        receptor="ampk/data/4CFE/receptor.pdb",
        box_center=(476.900, 42.270, 987.993),
        poses="ampk/expansion/results/screen/chembl3707246/poses.pdbqt",
        smiles="CC(C)Oc1ccc(-c2nc(-c3cccc4c3CC[C@@H]4NCCO)no2)cc1C#N"),
    "srt1720_ampk": dict(
        receptor="ampk/data/4CFE/receptor.pdb",
        box_center=(476.900, 42.270, 987.993),
        poses="ampk/results/screen_4CFE/srt1720/poses.pdbqt",
        smiles="C1CN(CCN1)CC2=CSC3=NC(=CN23)C4=CC=CC=C4NC(=O)C5=NC6=CC=CC=C6N=C5"),
    "netarsudil_bclxl": dict(
        receptor="bcl2/data/4QVX/receptor.pdb",
        box_center=(-19.186, 3.783, 5.752),
        poses="bcl2/expansion/results/screen/chembl4594250/poses.pdbqt",
        smiles="Cc1ccc(C(=O)OCc2ccc([C@@H](CN)C(=O)Nc3ccc4cnccc4c3)cc2)c(C)c1"),
}


def build(name):
    cfg = COMPLEXES[name]
    cache = {}
    topo, pos, removed = mg.prep_receptor(
        os.path.join(ROOT, cfg["receptor"]), cfg["box_center"], cache)
    file_smiles, models = mg.parse_pdbqt_models(os.path.join(ROOT, cfg["poses"]))
    lig_mol = mg.mol_from_pose(file_smiles or cfg["smiles"], models[0])
    off_mol, _charge_used = mg.off_molecule(lig_mol, "mmff94")
    lig_pos = off_mol.conformers[0]
    eng = mg.Mmgbsa(charge_method="mmff94", max_min_steps=0)
    prot_sys = eng.protein_system(topo)
    lig_sys, lig_topo = eng.ligand_system(off_mol)
    system = mg.merge_systems(prot_sys, lig_sys)
    charges = mg._nb_charges(prot_sys) + mg._nb_charges(lig_sys)
    elements = mg._element_symbols(topo) + mg._element_symbols(lig_topo)
    mg.add_gbsa(system, mg._ElementTopology(elements), charges)
    positions = mg._positions_to_nm_vec3(pos) + mg._positions_to_nm_vec3(lig_pos)
    return cfg, topo, system, positions, elements, removed


def add_hbond_constraints(system, elements):
    from openmm import unit
    bonds = []
    for force in system.getForces():
        if force.__class__.__name__ == "HarmonicBondForce":
            for i in range(force.getNumBonds()):
                a, b, length, k = force.getBondParameters(i)
                bonds.append((a, b, length))
    added = 0
    existing = {(system.getConstraintParameters(i)[0],
                 system.getConstraintParameters(i)[1])
                for i in range(system.getNumConstraints())}
    for a, b, length in bonds:
        if (elements[a] == "H" or elements[b] == "H") \
                and (a, b) not in existing and (b, a) not in existing:
            system.addConstraint(a, b, length)
            added += 1
    return added


def make_sim(system, positions, restraint_atoms=None):
    from openmm import LangevinMiddleIntegrator, Platform, unit
    from openmm.app import Simulation, Topology
    if restraint_atoms:
        from openmm import CustomExternalForce
        force = CustomExternalForce(
            "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        force.addGlobalParameter("k", 1000.0)
        for p in ("x0", "y0", "z0"):
            force.addPerParticleParameter(p)
        for i in restraint_atoms:
            p = positions[i]
            force.addParticle(i, [p.x, p.y, p.z])
        system.addForce(force)
    integ = LangevinMiddleIntegrator(300, 1.0, 0.002)
    sim = Simulation(Topology(), system, integ,
                     Platform.getPlatformByName("CPU"))
    sim.context.setPositions(positions)
    return sim


def kabsch_rmsd(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    diff = Pc @ R.T - Qc
    return float(np.sqrt((diff ** 2).sum() / len(P))), R, P.mean(0), Q.mean(0)


def run_md(name, ns):
    from openmm import LocalEnergyMinimizer, unit
    cfg, topo, system, positions, elements, removed = build(name)
    n_rec = topo.getNumAtoms()
    n_lig = len(elements) - n_rec
    print(name, "atoms", len(elements), "receptor", n_rec, "ligand", n_lig,
          "removed residues", removed, flush=True)
    add_hbond_constraints(system, elements)
    prot_heavy = [i for i in range(n_rec) if elements[i] != "H"]
    sim = make_sim(system, positions, restraint_atoms=prot_heavy)
    LocalEnergyMinimizer.minimize(sim.context, maxIterations=500)
    sim.context.setVelocitiesToTemperature(300)
    t0 = time.time()
    sim.step(25000)  # 50 ps equilibration, restrained
    print(name, "equil 50ps in", round(time.time() - t0, 1), "s", flush=True)
    # production: new system without restraint is complex; instead set k=0
    sim.context.setParameter("k", 0.0)
    state = sim.context.getState(getPositions=True)
    pos0 = np.array([[p.x, p.y, p.z] for p in state.getPositions()]) * 10.0
    lig_heavy = [n_rec + i for i in range(n_lig) if elements[n_rec + i] != "H"]
    lig0 = pos0[lig_heavy]
    # protein CA within 10 A of ligand centroid for alignment
    ca_idx = [a.index for a in topo.atoms() if a.name == "CA"]
    cent0 = lig0.mean(0)
    align_idx = [i for i in ca_idx
                 if np.linalg.norm(pos0[i] - cent0) < 10.0]
    # initial contact residues
    res_atoms = {}
    for res in topo.residues():
        res_atoms[res.index] = [a.index for a in res.atoms()
                                if elements[a.index] != "H"]
    contact_res = []
    for ri, idxs in res_atoms.items():
        if idxs and np.min(np.linalg.norm(
                pos0[idxs][:, None, :] - lig0[None, :, :], axis=2)) < 4.5:
            contact_res.append(ri)
    total_steps = int(ns * 500000)
    frame_every = 5000  # 10 ps
    rmsds, drifts, contacts = [], [], []
    t0 = time.time()
    done = 0
    while done < total_steps:
        sim.step(frame_every)
        done += frame_every
        st = sim.context.getState(getPositions=True)
        pos = np.array([[p.x, p.y, p.z] for p in st.getPositions()]) * 10.0
        _, R, pm, qm = kabsch_rmsd(pos[align_idx], pos0[align_idx])
        lig_aligned = (pos[lig_heavy] - pm) @ R.T + qm
        rmsd = float(np.sqrt(((lig_aligned - lig0) ** 2).sum()
                             / len(lig0)))
        rmsds.append(round(rmsd, 2))
        drifts.append(round(float(np.linalg.norm(
            lig_aligned.mean(0) - cent0)), 2))
        kept = 0
        for ri in contact_res:
            idxs = res_atoms[ri]
            if np.min(np.linalg.norm(
                    pos[idxs][:, None, :] - pos[lig_heavy][None, :, :],
                    axis=2)) < 4.5:
                kept += 1
        contacts.append(round(kept / max(len(contact_res), 1), 2))
        if done % 50000 == 0:
            print(name, f"{done*2/1000:.0f} ps", "rmsd", rmsds[-1],
                  "elapsed", round(time.time() - t0), "s", flush=True)
    wall = time.time() - t0
    out = dict(complex=name, ns=ns, wall_seconds=round(wall, 1),
               ns_per_day=round(ns / wall * 86400, 2),
               n_contact_residues=len(contact_res),
               ligand_rmsd_A=rmsds, centroid_drift_A=drifts,
               contact_retention=contacts,
               rmsd_median=round(float(np.median(rmsds)), 2),
               rmsd_max=round(float(np.max(rmsds)), 2),
               contact_retention_median=round(float(np.median(contacts)), 2),
               removed_residues=removed)
    path = os.path.join(BASE, "results", f"md_{name}.json")
    json.dump(out, open(path, "w"), indent=1)
    print(name, "done", out["rmsd_median"], out["rmsd_max"],
          out["contact_retention_median"], f"{wall:.0f}s")
    return out


def timing():
    for name in COMPLEXES:
        cfg, topo, system, positions, elements, removed = build(name)
        add_hbond_constraints(system, elements)
        sim = make_sim(system, positions)
        from openmm import LocalEnergyMinimizer
        LocalEnergyMinimizer.minimize(sim.context, maxIterations=100)
        sim.context.setVelocitiesToTemperature(300)
        t0 = time.time()
        sim.step(5000)  # 10 ps
        dt = time.time() - t0
        print(name, "atoms", len(elements), "10ps in", round(dt, 1),
              "s -> ns/day", round(0.01 / dt * 86400, 2), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "timing":
        timing()
    else:
        run_md(sys.argv[2], float(sys.argv[3]))
