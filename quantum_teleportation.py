# %% [markdown]
# # Project 12: Quantum Teleportation with Mid-Circuit Feed-Forward
# Teleports an unknown single-qubit state from q0 (Alice) to q2 (Bob) using one
# shared Bell pair and two classical bits.
#
# Install: `python -m pip install "qiskit[visualization]>=2.0" qiskit-aer numpy matplotlib pylatexenc`

# %% Imports and settings
import numpy as np
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit.library import UGate
from qiskit.primitives import StatevectorSampler
from qiskit.visualization import plot_histogram, plot_bloch_vector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, ReadoutError

SHOTS = 2048
SEED = 42
CLASSICAL_LIMIT = 2 / 3

# Named test states: (theta, phi, lambda)
NAMED_STATES = {
    "|0>": (0.0, 0.0, 0.0),
    "|1>": (np.pi, 0.0, 0.0),
    "|+>": (np.pi / 2, 0.0, 0.0),
    "|+i>": (np.pi / 2, np.pi / 2, 0.0),
}


def random_states(n=20, seed=SEED):
    """Angles for n states spread uniformly over the Bloch sphere."""
    rng = np.random.default_rng(seed)
    return [(float(np.arccos(1 - 2 * rng.random())),
             float(2 * np.pi * rng.random()), 0.0) for _ in range(n)]


# %% Teleportation circuit
def build_teleportation(angles, dynamic=True, skip_z=False):
    """Payload on q0, Bell pair on (q1, q2), then U-dagger check on q2.

    dynamic=True  -> mid-circuit measurement and if_test corrections
    dynamic=False -> deferred measurement (CX and CZ corrections)
    skip_z=True   -> deliberately omit the Z correction (negative test)
    """
    q = QuantumRegister(3, "q")
    crz = ClassicalRegister(1, "crz")     # from q0, controls Z
    crx = ClassicalRegister(1, "crx")     # from q1, controls X
    bob = ClassicalRegister(1, "cr_bob")  # verification bit
    qc = QuantumCircuit(q, crz, crx, bob)
    payload = UGate(*angles)

    qc.append(payload, [0])          # secret state
    qc.barrier()
    qc.h(1)                          # shared Bell pair
    qc.cx(1, 2)
    qc.barrier()
    qc.cx(0, 1)                      # Alice's Bell-basis rotation
    qc.h(0)

    if dynamic:
        qc.measure(0, crz[0])
        qc.measure(1, crx[0])
        with qc.if_test((crx, 1)):
            qc.x(2)
        if not skip_z:
            with qc.if_test((crz, 1)):
                qc.z(2)
    else:
        qc.cx(1, 2)
        if not skip_z:
            qc.cz(0, 2)
        qc.measure(0, crz[0])
        qc.measure(1, crx[0])

    qc.barrier(2)
    qc.append(payload.inverse(), [2])  # perfect teleportation returns |0>
    qc.measure(2, bob[0])
    return qc


def run(qc, noise=None, shots=SHOTS, seed=SEED):
    sim = AerSimulator(noise_model=noise, seed_simulator=seed)
    return sim.run(qc, shots=shots).result().get_counts()


def analyse(counts):
    """Return (fidelity, Alice outcome probabilities keyed 'crx crz')."""
    total = sum(counts.values())
    fidelity, alice = 0, {k: 0.0 for k in ("00", "01", "10", "11")}
    for key, n in counts.items():
        bob, crx, crz = key.split()  # Qiskit prints the last register first
        alice[crx + crz] += n / total
        if bob == "0":
            fidelity += n / total
    return fidelity, alice


# %% Test 1: ideal teleportation of named and random states
def test_ideal():
    print("TEST 1 - IDEAL DYNAMIC TELEPORTATION")
    for i, (name, angles) in enumerate(NAMED_STATES.items()):
        f, alice = analyse(run(build_teleportation(angles), seed=SEED + i))
        probs = ", ".join(f"{k}: {v:.1%}" for k, v in alice.items())
        print(f"{name:5s} F = {f:.4f} | Alice {probs}")
        assert f == 1.0
    fids = [analyse(run(build_teleportation(a)))[0] for a in random_states()]
    print(f"20 random states: mean F = {np.mean(fids):.4f}, min F = {min(fids):.4f}")
    assert min(fids) == 1.0


# %% Test 2: cross-check the deferred version with StatevectorSampler
def test_statevector_sampler():
    # StatevectorSampler cannot run if_test, so it checks the deferred circuit.
    print("\nTEST 2 - DEFERRED MEASUREMENT ON StatevectorSampler")
    circuits = [build_teleportation(a, dynamic=False) for a in random_states()]
    results = StatevectorSampler(seed=SEED).run(circuits, shots=SHOTS).result()
    fids = [r.data.cr_bob.get_counts().get("0", 0) / SHOTS for r in results]
    print(f"20 random states: min F = {min(fids):.4f}")
    assert min(fids) == 1.0


# %% Test 3: what happens if the Z correction is forgotten
def test_missing_z():
    print("\nTEST 3 - Z CORRECTION REMOVED (should break |+> but not |0>)")
    out = {}
    for name, angles in NAMED_STATES.items():
        out[name] = analyse(run(build_teleportation(angles, skip_z=True)))[0]
        print(f"{name:5s} F = {out[name]:.4f}")
    return out


# %% Test 4: noise benchmark
def make_noise(p):
    """Depolarizing error p on two-qubit gates, p/10 on one-qubit gates,
    and readout bit-flip probability p."""
    noise = NoiseModel()
    noise.add_all_qubit_quantum_error(depolarizing_error(p, 2), ["cx", "cz"])
    noise.add_all_qubit_quantum_error(depolarizing_error(p / 10, 1), ["u", "h", "x", "z"])
    noise.add_all_qubit_readout_error(ReadoutError([[1 - p, p], [p, 1 - p]]))
    return noise


def noise_benchmark(levels=(0.0, 0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)):
    print("\nTEST 4 - AVERAGE FIDELITY OVER 20 STATES UNDER NOISE")
    print("noise p | dynamic | deferred")
    states = random_states()
    table = []
    for p in levels:
        noise = make_noise(p) if p else None
        row = [p]
        for dynamic in (True, False):
            row.append(float(np.mean([
                analyse(run(build_teleportation(a, dynamic), noise, seed=SEED + i))[0]
                for i, a in enumerate(states)])))
        table.append(row)
        print(f"{p:7.2f} | {row[1]:.4f}  | {row[2]:.4f}")
    return table


# %% Extension: entanglement swapping (quantum repeater)
def entanglement_swapping():
    q = QuantumRegister(4, "q")
    m = ClassicalRegister(1, "mz")
    n = ClassicalRegister(1, "mx")
    check = ClassicalRegister(2, "check")
    qc = QuantumCircuit(q, m, n, check)
    qc.h(0); qc.cx(0, 1)             # Bell pair A
    qc.h(2); qc.cx(2, 3)             # Bell pair B
    qc.barrier()
    qc.cx(1, 2); qc.h(1)             # Bell measurement at the middle node
    qc.measure(1, m[0]); qc.measure(2, n[0])
    with qc.if_test((n, 1)):
        qc.x(3)
    with qc.if_test((m, 1)):
        qc.z(3)
    qc.barrier()
    qc.cx(0, 3); qc.h(0)             # |Phi+> on (q0, q3) must decode to 00
    qc.measure(0, check[0]); qc.measure(3, check[1])
    counts = run(qc)
    success = sum(v for k, v in counts.items() if k.split()[0] == "00") / SHOTS
    print(f"\nEXTENSION - q0 and q3 found in |Phi+> in {success:.1%} of shots")
    assert success == 1.0
    return qc


# %% Figures
def bloch(angles):
    t, p, _ = angles
    return [np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)]


def save_figures(table, swap_circuit):
    def save(fig, name):
        fig.savefig(name, dpi=180, bbox_inches="tight")
        plt.close(fig)

    demo = NAMED_STATES["|+i>"]
    save(build_teleportation(demo).draw("mpl", fold=-1), "circuit_dynamic.png")
    save(build_teleportation(demo, dynamic=False).draw("mpl", fold=-1), "circuit_deferred.png")
    save(swap_circuit.draw("mpl", fold=-1), "circuit_swapping.png")
    save(plot_histogram(run(build_teleportation(demo)), title="Teleporting |+i> (cr_bob crx crz)"),
         "histogram_plus_i.png")
    save(plot_bloch_vector(bloch(demo), title="Payload |+i>"), "bloch_payload.png")

    p, dyn, dfr = zip(*table)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(p, dyn, "o-", label="Dynamic feed-forward")
    ax.plot(p, dfr, "s--", label="Deferred measurement")
    ax.axhline(CLASSICAL_LIMIT, color="red", linestyle=":", label="Classical limit 2/3")
    ax.set_xlabel("Noise probability p")
    ax.set_ylabel("Average fidelity F")
    ax.grid(alpha=0.3)
    ax.legend()
    save(fig, "fidelity_vs_noise.png")


# %% Run everything
if __name__ == "__main__":
    test_ideal()
    test_statevector_sampler()
    test_missing_z()
    table = noise_benchmark()
    swap = entanglement_swapping()
    save_figures(table, swap)
    print("\nAll checks passed. PNG figures saved in the current folder.")
