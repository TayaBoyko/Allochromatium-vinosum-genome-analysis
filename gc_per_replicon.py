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


sequences = {}
current_name = None

with open('GCF_000025485.1_ASM2548v1_genomic.fna', 'r') as file:
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                current_name = line[1:]
                sequences[current_name] = ''
            elif current_name is not None:
                sequences[current_name] += line.upper()

for name, sequence in sequences.items():
        gc = count_gc(sequence)
        print(f'{name}:')
        print(f'Length: {len(sequence)} bp')
        print(f'GC: {gc:.2f}%')
        print()