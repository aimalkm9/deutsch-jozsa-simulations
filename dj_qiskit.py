"""
Deutsch-Jozsa algorithm as a gate-model circuit (Qiskit + Aer simulator).

Oracles supported (n input qubits + 1 ancilla):
    constant : f(x) = c
    balanced : f(x) = b . x (+) c,   with b != 0

Run from the repository root:
    python src/dj_qiskit.py
"""

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

SEED = 12345  # fixed so that every run, on every machine, gives the same counts


def dj_oracle(n, kind, b=1, c=0):
    """kind = 'constant' or 'balanced'.
    constant : f(x) = c
    balanced : f(x) = b . x (+) c,  with b != 0"""
    oracle = QuantumCircuit(n + 1, name="Uf")
    if kind == "balanced":
        assert b != 0, "b must be non-zero for a balanced function"
        for i in range(n):
            if (b >> i) & 1:
                oracle.cx(i, n)
    if c == 1:
        oracle.x(n)
    return oracle


def dj_circuit(n, oracle):
    qc = QuantumCircuit(n + 1, n)
    qc.x(n)                            # ancilla |0> -> |1>
    qc.h(range(n + 1))                 # first Hadamard layer
    qc.barrier()
    qc.compose(oracle, inplace=True)   # oracle U_f
    qc.barrier()
    qc.h(range(n))                     # final Hadamard on the input register
    qc.measure(range(n), range(n))
    return qc


def run_dj(n, kind, b=1, c=0, shots=1024):
    qc = dj_circuit(n, dj_oracle(n, kind, b, c))
    sim = AerSimulator()
    compiled = transpile(qc, sim, seed_transpiler=SEED)
    counts = sim.run(compiled, shots=shots, seed_simulator=SEED).result().get_counts()
    verdict = "constant" if counts.get("0" * n, 0) == shots else "balanced"
    return counts, verdict


if __name__ == "__main__":
    n = 2
    print(run_dj(n, "constant", c=0))          # f(x) = 0
    print(run_dj(n, "constant", c=1))          # f(x) = 1
    print(run_dj(n, "balanced", b=0b11))       # f(x) = x1 (+) x2
    print(run_dj(n, "balanced", b=0b01))       # f(x) = x1
