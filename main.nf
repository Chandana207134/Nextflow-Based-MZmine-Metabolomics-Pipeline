nextflow.enable.dsl=2

// Parameters
params.input = "data/*.mzML"
params.outdir = "results"

log.info """
    ===================================
    MS Data Processing Pipeline
    ===================================
    Input files      : ${params.input}
    Output directory : ${params.outdir}
    ===================================
    """

// Process 1: Extract features from mzML files
process EXTRACT_FEATURES {
    tag "$sample_id"
    publishDir "${params.outdir}/features", mode: 'copy'
    memory '2 GB'
    cpus 1
    
    input:
    tuple val(sample_id), path(mzml_file)
    
    output:
    tuple val(sample_id), path("${sample_id}_features.csv"), emit: features
    path "${sample_id}_info.txt", emit: info
    
    script:
    """
    #!/usr/bin/env python3
    import xml.etree.ElementTree as ET
    import base64
    import struct
    import sys
    import gzip
    
    print(f"Processing ${sample_id} from ${mzml_file}...")
    
    features = []
    n_spectra = 0
    ms1_spectra = 0
    errors = 0
    
    try:
        # Parse mzML
        tree = ET.parse('${mzml_file}')
        root = tree.getroot()
        
        # Find namespace
        ns = {'mzml': 'http://psi.hupo.org/ms/mzml'}
        
        # Extract spectra
        for i, spectrum in enumerate(root.findall('.//mzml:spectrum', ns)):
            n_spectra += 1
            
            # Get MS level
            ms_level_elem = spectrum.find('.//mzml:cvParam[@name="ms level"]', ns)
            if ms_level_elem is not None and ms_level_elem.get('value') == '1':
                ms1_spectra += 1
                
                # Get retention time
                rt_elem = spectrum.find('.//mzml:cvParam[@name="scan start time"]', ns)
                rt = float(rt_elem.get('value', 0)) if rt_elem is not None else 0
                
                # Get binary data arrays
                binary_arrays = spectrum.findall('.//mzml:binaryDataArray', ns)
                
                mz_array = None
                int_array = None
                
                for bd in binary_arrays:
                    # Check if this is m/z or intensity array
                    is_mz = bd.find('.//mzml:cvParam[@name="m/z array"]', ns) is not None
                    is_int = bd.find('.//mzml:cvParam[@name="intensity array"]', ns) is not None
                    
                    if not (is_mz or is_int):
                        continue
                    
                    # Get binary element
                    binary_elem = bd.find('.//mzml:binary', ns)
                    if binary_elem is None or not binary_elem.text:
                        continue
                    
                    try:
                        # Decode base64
                        decoded = base64.b64decode(binary_elem.text)
                        
                        # Check compression
                        is_zlib = bd.find('.//mzml:cvParam[@accession="MS:1000574"]', ns) is not None
                        if is_zlib:
                            import zlib
                            decoded = zlib.decompress(decoded)
                        
                        # Check precision (32 or 64 bit)
                        is_64bit = bd.find('.//mzml:cvParam[@accession="MS:1000523"]', ns) is not None
                        is_32bit = bd.find('.//mzml:cvParam[@accession="MS:1000521"]', ns) is not None
                        
                        if is_64bit:
                            fmt = 'd'  # double
                            size = 8
                        elif is_32bit:
                            fmt = 'f'  # float
                            size = 4
                        else:
                            # Try to guess
                            if len(decoded) % 8 == 0:
                                fmt = 'd'
                                size = 8
                            else:
                                fmt = 'f'
                                size = 4
                        
                        # Unpack binary data
                        num_values = len(decoded) // size
                        values = struct.unpack('<' + fmt * num_values, decoded)
                        
                        if is_mz:
                            mz_array = values
                        elif is_int:
                            int_array = values
                            
                    except Exception as e:
                        errors += 1
                        if errors <= 3:
                            print(f"Error decoding binary: {e}")
                        continue
                
                # Extract features
                if mz_array and int_array and len(mz_array) == len(int_array):
                    for mz, intensity in zip(mz_array, int_array):
                        if intensity > 1000:  # Noise threshold
                            features.append((mz, intensity, rt, i))
        
        print(f"Total spectra: {n_spectra}")
        print(f"MS1 spectra: {ms1_spectra}")
        print(f"Features extracted: {len(features)}")
        if errors > 0:
            print(f"Decoding errors: {errors}")
        
    except Exception as e:
        print(f"Error parsing file: {e}")
        import traceback
        traceback.print_exc()
    
    # Write output CSV
    with open('${sample_id}_features.csv', 'w') as f:
        f.write('mz,intensity,rt,scan_number\\n')
        if features:
            # Sort by intensity and keep top 50000
            features_sorted = sorted(features, key=lambda x: x[1], reverse=True)[:50000]
            for mz, intensity, rt, scan in features_sorted:
                f.write(f'{mz:.4f},{intensity:.2f},{rt:.2f},{scan}\\n')
        else:
            f.write('0.0,0.0,0.0,0\\n')
    
    # Write info file
    with open('${sample_id}_info.txt', 'w') as f:
        f.write(f'Sample: ${sample_id}\\n')
        f.write(f'Input file: ${mzml_file}\\n')
        f.write(f'Total spectra: {n_spectra}\\n')
        f.write(f'MS1 spectra: {ms1_spectra}\\n')
        f.write(f'Features extracted: {len(features)}\\n')
        if errors > 0:
            f.write(f'Decoding errors: {errors}\\n')
    
    print(f"✓ Created ${sample_id}_features.csv with {len(features)} features")
    """
}

// Process 2: Combine all features
process COMBINE_FEATURES {
    publishDir "${params.outdir}/summary", mode: 'copy'
    memory '3 GB'
    
    input:
    path(feature_files)
    
    output:
    path "combined_features.csv", emit: combined
    path "summary_stats.txt", emit: stats
    
    script:
    """
    #!/usr/bin/env python3
    import pandas as pd
    import glob
    
    print("Combining features from all samples...")
    
    all_features = []
    stats = []
    
    for f in sorted(glob.glob('*_features.csv')):
        sample = f.replace('_features.csv', '')
        print(f"Reading {f}...")
        
        try:
            df = pd.read_csv(f)
            df = df[df['mz'] > 0]
            
            if len(df) > 0:
                df['sample'] = sample
                all_features.append(df)
                
                stats.append({
                    'sample': sample,
                    'n_features': len(df),
                    'total_intensity': df['intensity'].sum(),
                    'mean_intensity': df['intensity'].mean(),
                    'mz_min': df['mz'].min(),
                    'mz_max': df['mz'].max(),
                    'rt_min': df['rt'].min(),
                    'rt_max': df['rt'].max()
                })
                print(f"  {sample}: {len(df):,} features")
        except Exception as e:
            print(f"Error reading {f}: {e}")
    
    if all_features:
        combined = pd.concat(all_features, ignore_index=True)
        combined.to_csv('combined_features.csv', index=False)
        print(f"\\n✓ Combined {len(combined):,} total features from {len(stats)} samples")
    else:
        pd.DataFrame(columns=['mz', 'intensity', 'rt', 'scan_number', 'sample']).to_csv('combined_features.csv', index=False)
        print("No features to combine")
    
    # Write summary
    with open('summary_stats.txt', 'w') as f:
        f.write("=" * 60 + "\\n")
        f.write("MS Data Processing Summary\\n")
        f.write("=" * 60 + "\\n\\n")
        
        if stats:
            for s in stats:
                f.write(f"Sample: {s['sample']}\\n")
                f.write(f"  Features detected: {s['n_features']:,}\\n")
                f.write(f"  Total intensity: {s['total_intensity']:.2e}\\n")
                f.write(f"  Mean intensity: {s['mean_intensity']:.2f}\\n")
                f.write(f"  m/z range: {s['mz_min']:.2f} - {s['mz_max']:.2f}\\n")
                f.write(f"  RT range: {s['rt_min']:.2f} - {s['rt_max']:.2f} min\\n")
                f.write("\\n")
            
            f.write(f"Total samples: {len(stats)}\\n")
            f.write(f"Total features: {sum(s['n_features'] for s in stats):,}\\n")
        else:
            f.write("No data processed\\n")
    """
}

// Process 3: Generate plots
process VISUALIZE {
    publishDir "${params.outdir}/plots", mode: 'copy'
    memory '2 GB'
    
    input:
    path combined_csv
    
    output:
    path "*.png"
    
    script:
    """
    #!/usr/bin/env python3
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    
    print("Creating visualizations...")
    
    df = pd.read_csv('${combined_csv}')
    
    if len(df) == 0 or (len(df) == 1 and df['mz'].iloc[0] == 0):
        print("No data to plot")
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, 'No data available', ha='center', va='center')
        plt.savefig('placeholder.png')
        plt.close()
    else:
        print(f"Plotting {len(df):,} features from {df['sample'].nunique()} samples")
        
        # Plot 1: m/z vs RT scatter
        fig, ax = plt.subplots(figsize=(12, 8))
        for sample in df['sample'].unique():
            sample_df = df[df['sample'] == sample]
            if len(sample_df) > 2000:
                sample_df = sample_df.sample(2000)
            ax.scatter(sample_df['rt'], sample_df['mz'], alpha=0.6, label=sample, s=10)
        ax.set_xlabel('Retention Time (min)', fontsize=12)
        ax.set_ylabel('m/z', fontsize=12)
        ax.set_title('Feature Distribution (m/z vs RT)', fontsize=14)
        ax.legend()
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig('feature_distribution.png', dpi=150)
        plt.close()
        
        # Plot 2: Intensity distribution
        fig, ax = plt.subplots(figsize=(12, 8))
        for sample in df['sample'].unique():
            sample_df = df[df['sample'] == sample]
            ax.hist(np.log10(sample_df['intensity'] + 1), bins=50, alpha=0.5, label=sample)
        ax.set_xlabel('log10(Intensity)', fontsize=12)
        ax.set_ylabel('Count', fontsize=12)
        ax.set_title('Intensity Distribution', fontsize=14)
        ax.legend()
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig('intensity_distribution.png', dpi=150)
        plt.close()
        
        # Plot 3: Feature count per sample
        fig, ax = plt.subplots(figsize=(10, 6))
        feature_counts = df.groupby('sample').size()
        ax.bar(range(len(feature_counts)), feature_counts.values)
        ax.set_xlabel('Sample', fontsize=12)
        ax.set_ylabel('Number of Features', fontsize=12)
        ax.set_title('Features per Sample', fontsize=14)
        ax.set_xticks(range(len(feature_counts)))
        ax.set_xticklabels(feature_counts.index, rotation=45, ha='right')
        ax.grid(True, alpha=0.3, axis='y')
        plt.tight_layout()
        plt.savefig('feature_counts.png', dpi=150)
        plt.close()
        
        # Plot 4: m/z histogram
        fig, ax = plt.subplots(figsize=(12, 6))
        ax.hist(df['mz'], bins=100, edgecolor='black', alpha=0.7)
        ax.set_xlabel('m/z', fontsize=12)
        ax.set_ylabel('Frequency', fontsize=12)
        ax.set_title('m/z Distribution (All Samples)', fontsize=14)
        ax.grid(True, alpha=0.3, axis='y')
        plt.tight_layout()
        plt.savefig('mz_histogram.png', dpi=150)
        plt.close()
        
        print("✓ All plots created")
    """
}

// Main workflow
workflow {
    Channel
        .fromPath(params.input)
        .map { file -> tuple(file.baseName, file) }
        .set { input_ch }
    
    EXTRACT_FEATURES(input_ch)
    combined = COMBINE_FEATURES(EXTRACT_FEATURES.out.features.map { it[1] }.collect())
    VISUALIZE(combined.combined)
}

workflow.onComplete {
    log.info """
    ========================================
    Pipeline Complete!
    ========================================
    Duration    : ${workflow.duration}
    Success     : ${workflow.success}
    Results in  : ${params.outdir}/
      - features/  : Individual sample CSVs
      - summary/   : Combined data + stats
      - plots/     : Visualizations
    ========================================
    """
}
