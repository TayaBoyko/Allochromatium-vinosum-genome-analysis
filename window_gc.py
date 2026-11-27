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
    '''Calculate GC% in sliding windows and save results as a table.'''

    length = len(sequence)
    positions = list(range(0, length - window_size + 1, step))
    final_start = length - window_size # Include the final window to cover the end of the sequence
    if final_start not in positions and final_start >= 0:
        positions.append(final_start)

    gc_values = []
    middle_positions = []

    with open(output_file, 'w') as file:
        file.write('Start\tEnd\tMiddle\tGC_percent\n')

        for start in positions:
            window = sequence[start : start + window_size]
            gc = count_gc(window)
            start_position = start + 1
            end_position = start + window_size
            middle_position = (start_position + end_position) / 2
            gc_values.append(gc)
            middle_positions.append(middle_position)
            file.write(f'{start_position}\t{end_position}\t{middle_position:.1f}\t{gc:.2f}\n')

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