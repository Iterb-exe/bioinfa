import sys
import xml.etree.ElementTree as ET
import time
import random

def score_sequence(seq, target_counts, k):
    """Funkcja celu (covered(R)): nagradza pokrycie do limitu r(s)."""
    current_counts = {}
    score = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        if kmer in target_counts:
            current_counts[kmer] = current_counts.get(kmer, 0) + 1
            if current_counts[kmer] <= target_counts[kmer]:
                score += 1
    return score

def greedy_start(s0, n, k, spectrum):
    """Start zachłanny: buduje sekwencję szukając największego nakładania."""
    seq = s0
    available = spectrum.copy()
    
    while len(seq) < n:
        best_ov = -1
        best_kmer = None
        
        for kmer, count in available.items():
            if count > 0:
                # Szukamy nakładania końcówki sekwencji z początkiem k-meru
                max_ov = min(len(seq), k) - 1
                for i in range(max_ov, -1, -1):
                    if seq.endswith(kmer[:i]):
                        if i > best_ov:
                            best_ov = i
                            best_kmer = kmer
                        break
        
        if best_kmer:
            seq += best_kmer[best_ov:]
            available[best_kmer] -= 1
        else:
            # Jeśli utknęliśmy (Err-), dopełniamy sztucznie
            seq += 'A'
            
    return seq[:n]

def solve_heuristic():
    start_time = time.time()
    
    # 1. Parsowanie XML
    xml_data = sys.stdin.read()
    if not xml_data.strip():
        return
        
    root = ET.fromstring(xml_data)
    n = int(root.attrib.get('length', 0))
    s0 = root.attrib.get('start', '')
    
    spectrum = {}
    for probe in root.findall('.//probe'):
        pattern = probe.attrib.get('pattern')
        if pattern:
            spectrum[pattern] = spectrum.get(pattern, 0) + 1
            
    if not spectrum:
        print(s0.ljust(n, 'A'))
        return
        
    k = len(list(spectrum.keys())[0])
    
    # 2. R = greedy(S0)
    current_seq = greedy_start(s0, n, k, spectrum)
    best_seq = current_seq
    best_score = score_sequence(current_seq, spectrum, k)
    
    # 3. Tabu Search parametry
    tabu_list = []
    tabu_tenure = 5
    
    # GŁÓWNA PĘTLA - repeat until limit (95 sekund)
    while time.time() - start_time < 95.0:
        best_neighbor = None
        best_neighbor_score = -1
        best_move = None
        
        # Wybieramy losowy k-mer ze spektrum, żeby wygenerować ruchy (sąsiedztwo)
        target_kmer = random.choice(list(spectrum.keys()))
        
        # Próbujemy wstawić (nadpisać) ten k-mer w każdej możliwej pozycji
        for i in range(n - k + 1):
            if i in tabu_list:
                continue # Discard tabu moves
                
            # Mutacja (insert/overwrite)
            neighbor_seq = current_seq[:i] + target_kmer + current_seq[i+k:]
            neighbor_score = score_sequence(neighbor_seq, spectrum, k)
            
            # Choose move with best F(R)
            if neighbor_score > best_neighbor_score:
                best_neighbor_score = neighbor_score
                best_neighbor = neighbor_seq
                best_move = i
                
        # Update R, tabu, best
        if best_neighbor:
            current_seq = best_neighbor
            tabu_list.append(best_move)
            if len(tabu_list) > tabu_tenure:
                tabu_list.pop(0) # Najstarsze zakazy wygasają
                
            if best_neighbor_score > best_score:
                best_score = best_neighbor_score
                best_seq = best_neighbor

    # 4. Return best (Tylko czysta sekwencja!)
    print(best_seq)

if __name__ == "__main__":
    solve_heuristic()