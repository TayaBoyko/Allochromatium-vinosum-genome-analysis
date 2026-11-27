import matplotlib.pyplot as plt


def read_gc_table(filename):
    '''Read GC content data from a tab-separated file.'''

    positions = []
    gc_values = []

    with open(filename, 'r') as file:
        next(file)  # Skip header
        for line in file:
            parts = line.strip().split('\t')
            positions.append(float(parts[2]))
            gc_values.append(float(parts[3]))

    return positions, gc_values


def draw_linear_map(positions, gc_values, output_file, y_min, y_max):
    '''Draw a linear GC content plot.'''

    fig, ax = plt.subplots(figsize=(12, 5))

    ax.plot(positions, gc_values, linewidth=1)

    ax.set_xlabel('Позиция (п.н.)')
    ax.set_ylabel('GC (%)')

    ax.set_ylim(y_min, y_max)

    ax.grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close(fig)


data = {}

for filename in ('NC_013851.1_Allochromatium_vinosum_DSM_180,_complete_sequence_GC.txt',
                 'NC_013852.1_Allochromatium_vinosum_DSM_180_plasmid_pALVIN01,_complete_sequence_GC.txt',
                 'NC_013862.1_Allochromatium_vinosum_DSM_180_plasmid_pALVIN02,_complete_sequence_GC.txt'):
    positions, gc_values = read_gc_table(filename)
    data[filename.replace('.txt', '')] = {'positions': positions, 'gc_values': gc_values}

all_gc_values = [gc for replicon in data.values() for gc in replicon['gc_values']]
gc_min = min(all_gc_values)
gc_max = max(all_gc_values)
y_min = gc_min - 1
y_max = gc_max + 1

for name, table in data.items():
    draw_linear_map(table['positions'], table['gc_values'], f'{name}_linear.png', y_min, y_max)
    print(f'{name}: map saved.')