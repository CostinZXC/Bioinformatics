import random
import csv
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_extraction.text import CountVectorizer

def generate_synthetic_data(model_type="Intra-model", genome_len=50000):
    bases = ["A", "C", "G", "T"]
    genome = [random.choice(bases) for _ in range(genome_len)]
    
    core_motif = "TTGACA" + "N"*17 + "TATAAT" 
    
    def create_instance(mutation_rate=0.05):
        seq = []
        for char in core_motif:
            if char == "N" or random.random() < mutation_rate:
                seq.append(random.choice(bases))
            else:
                seq.append(char)
        flank_left = [random.choice(bases) for _ in range(35)]
        flank_right = [random.choice(bases) for _ in range(100 - 35 - len(seq))]
        return "".join(flank_left + seq + flank_right)

    true_positions = [10000, 25000, 40000]
    for pos in true_positions:
        instance = create_instance(mutation_rate=0.05)
        genome[pos : pos + len(instance)] = list(instance)
        
    genome_seq = "".join(genome)
    
    mut_rate = 0.05 if model_type == "Intra-model" else 0.18
    pos_examples = [create_instance(mutation_rate=mut_rate) for _ in range(30)]
    
    return "E_coli_sintetic_test", genome_seq, pos_examples, true_positions

MODEL_TYPE = "Intra-model" 
WINDOW_SIZE = 100
STEP_SIZE = 20
KMER_SIZE = 4
THRESHOLD = 0.75

def get_kmers(seq, k):
    return " ".join([seq[i:i+k] for i in range(len(seq) - k + 1)])

genome_id, genome_seq, pos_seqs, true_positions = generate_synthetic_data(MODEL_TYPE)
print(f"Genom sintetic generat: {genome_id} ({len(genome_seq):,} bp)")
print(f"Structuri ascunse la pozitiile: {true_positions}")

neg_seqs = [
    genome_seq[start:start + WINDOW_SIZE]
    for start in [random.randint(0, len(genome_seq) - WINDOW_SIZE) for _ in range(len(pos_seqs) * 3)]
]

train_texts = [get_kmers(s, KMER_SIZE) for s in pos_seqs + neg_seqs]
y_train = [1] * len(pos_seqs) + [0] * len(neg_seqs)

vectorizer = CountVectorizer()
X_train = vectorizer.fit_transform(train_texts)

clf = RandomForestClassifier(n_estimators=100, random_state=42)
clf.fit(X_train, y_train)

positions = []
windows_text = []
for i in range(0, len(genome_seq) - WINDOW_SIZE + 1, STEP_SIZE):
    positions.append(i + WINDOW_SIZE // 2)
    windows_text.append(get_kmers(genome_seq[i:i+WINDOW_SIZE], KMER_SIZE))

X_genome = vectorizer.transform(windows_text)
scores = clf.predict_proba(X_genome)[:, 1]

hits = [(pos, round(sc, 3)) for pos, sc in zip(positions, scores) if sc >= THRESHOLD]
with open("structuri_detectate.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["Pozitie_Centru", "Scor"])
    writer.writerows(hits)

print(f"Regiuni detectate peste pragul {THRESHOLD}: {len(hits)}")

plt.figure(figsize=(12, 5))
plt.plot(positions, scores, color='#1f77b4', linewidth=1.2, label='Scor ML (Sliding Window)')
plt.axhline(y=THRESHOLD, color='red', linestyle='--', label=f'Prag detecție ({THRESHOLD})')

for idx, tp in enumerate(true_positions):
    plt.axvline(x=tp + 50, color='green', linestyle=':', alpha=0.7, label='Structură reală' if idx == 0 else "")

plt.title(f"Detectie Structuri Functionale - {genome_id} ({MODEL_TYPE})")
plt.xlabel("Pozitia in genom (bp)")
plt.ylabel("Probabilitate (Scor)")
plt.ylim(0, 1.05)
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()