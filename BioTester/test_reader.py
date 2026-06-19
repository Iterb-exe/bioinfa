import os
import xml.etree.ElementTree as ET


def parse_dna_attribute(xml_path):
    """Return the value of the 'dna' attribute from the root <dna> tag."""
    tree = ET.parse(xml_path)
    root = tree.getroot()
    return root.attrib.get('dna', '')


def sort_key(path):
    """Return a tuple for sorting filenames like bio_50_5_5_c.xml."""
    base = os.path.basename(path)
    name, _ = os.path.splitext(base)
    parts = name.split('_')
    if len(parts) >= 4:
        try:
            n1 = int(parts[1])
            n2 = int(parts[2])
            n3 = int(parts[3])
            suffix = parts[4] if len(parts) > 4 else ''
            return (n1, n2, n3, suffix)
        except ValueError:
            pass
    # Fallback ensures non-conforming names sort last and alphabetically
    return (float('inf'), float('inf'), float('inf'), base)


def prefix_key(name):
    """Return filename prefix without the trailing suffix like bio_50_5_5"""
    base, _ = os.path.splitext(name)
    parts = base.split('_')
    if len(parts) > 4:
        return '_'.join(parts[:4])
    return base
