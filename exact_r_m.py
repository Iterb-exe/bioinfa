import sys
import xml.etree.ElementTree as ET
import time

def overlap(s1, s2):
    """Oblicza największe nakładanie (sufiks s1 z prefiksem s2)."""
    max_ov = min(len(s1), len(s2)) - 1
    for i in range(max_ov, -1, -1):
        if s1.endswith(s2[:i]):
            return i
    return 0

def score_sequence(seq, target_counts, k):
    """Funkcja celu: liczy poprawne k-mery do limitu liczności r(s)."""
    current_counts = {}
    score = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        if kmer in target_counts:
            current_counts[kmer] = current_counts.get(kmer, 0) + 1
            if current_counts[kmer] <= target_counts[kmer]:
                score += 1
    return score

def solve_exact():
    start_time = time.time()
    
    # 1. Parsowanie XML ze standardowego wejścia (stdin)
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
    
    # 2. Inicjalizacja zmiennych do przeszukiwania
    best_seq = s0.ljust(n, 'A')
    max_score = -1
    
    # 3. DFS - Algorytm Dokładny
    # Stos przechowuje krotki: (aktualna_sekwencja)
    stack = [s0]
    
    while stack:
        # Zabezpieczenie limitu czasu (100s) - przerywamy po 95s
        if time.time() - start_time > 95.0:
            break
            
        current_seq = stack.pop()
        
        # Jeśli osiągnęliśmy docelową długość N, oceniamy i ewentualnie zapisujemy
        if len(current_seq) == n:
            current_score = score_sequence(current_seq, spectrum, k)
            if current_score > max_score:
                max_score = current_score
                best_seq = current_seq
            continue
            
        # Rozbudowa sekwencji o kolejne k-mery
        for kmer in spectrum.keys():
            ov = overlap(current_seq, kmer)
            # Koszt przejścia: dopisujemy tylko brakującą końcówkę
            next_seq = current_seq + kmer[ov:]
            
            # Przeszukujemy tylko ścieżki, które nie przekraczają N
            if len(next_seq) <= n:
                stack.append(next_seq)
                
    # 4. Standard Wyjścia - TYLKO zrekonstruowana sekwencja
    print(best_seq)

if __name__ == "__main__":
    solve_exact()