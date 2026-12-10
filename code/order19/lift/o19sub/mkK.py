import sys, json
def rows_of(key, k=4):
    cols = key.split('|'); return [''.join(c[a] for c in cols) for a in range(k)]
def fakeK(rows):
    return ','.join(rows + ['0' * 17] * (17 - len(rows)))
if __name__ == '__main__':
    o = json.load(open(sys.argv[1])); key = list(o)[int(sys.argv[2])]
    print(fakeK(rows_of(key, int(sys.argv[3]) if len(sys.argv) > 3 else 4)))
