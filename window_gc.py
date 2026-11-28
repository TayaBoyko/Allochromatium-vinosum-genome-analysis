window_size = 5000
step = 1000

def count_gc(seq):
    '''Calculate GC%.'''

    g = seq.count('G')
    c = seq.count('C')
    a = seq.count('A')
    t = seq.count('T')
    total = g + c + a + t
    if total == 0:
        return 0
    return (g + c) / total * 100


def analyze_sequence(sequence, output_file):
    '''Calculate GC% in sliding windows for a circular sequence.'''

    length = len(sequence)
    results = []
    circular_sequence = sequence + sequence[:window_size]

    for start in range(0, length, step):
        window = circular_sequence[start : start + window_size]
        gc = count_gc(window)
        start_position = start + 1
        end_position = start + window_size
        middle_position = (start + window_size / 2) % length
        if middle_position == 0:
            middle_position = length
        results.append((start_position, end_position, middle_position, gc))

    def get_middle(row):
        return row[2]

    results.sort(key=get_middle)

    with open(output_file, 'w') as file:
        file.write('Start\tEnd\tMiddle\tGC_percent\n')
        for start, end, middle, gc in results:
            file.write(f'{start}\t{end}\t{middle:.1f}\t{gc:.2f}\n')

    middle_positions = [row[2] for row in results]
    gc_values = [row[3] for row in results]

    return middle_positions, gc_values


sequences = {}
current_name = None

with open('GCF_000025485.1_ASM2548v1_genomic.fna', 'r') as file:
    for line in file:
        line = line.strip()
        if line.startswith('>'):
            current_name = line[1:].replace(' ', '_')
            sequences[current_name] = ''
        elif current_name is not None:
            sequences[current_name] += line.upper()

for name, sequence in sequences.items():
    output_file = f'{name}_GC.txt'
    positions, gc_values = analyze_sequence(sequence, output_file)
    print(f'{name}: {len(gc_values)} windows. Saved to {output_file}\n')