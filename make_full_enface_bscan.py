"""
make_full_enface_bscan.py

4개 서브볼륨(sub1~sub4)의 fringes + segmentation layers를 활용하여
2000×2000 full-volume en-face 이미지와 B-scan overlay를 생성한다.

MATLAB pipeline 기준 처리 순서:
  fringes [z, x, y]  →  IFFT(axis=0)  →  depth crop  →  img [512, x, y]
  segmentation layers (ILM 등)  →  [x, y], 값은 cropped 이미지 기준 depth index

서브볼륨 배치 (ind2sub([2,2], subvol), column-major):
  sub1(m=1,n=1): 좌상  x=[0,1112)  y=[0,1112)     center=(556,556)
  sub2(m=2,n=1): 우상  x=[888,2000) y=[0,1112)     center=(1444,556)
  sub3(m=1,n=2): 좌하  x=[0,1112)  y=[888,2000)    center=(556,1444)
  sub4(m=2,n=2): 우하  x=[888,2000) y=[888,2000)   center=(1444,1444)

overlap 영역은 nearest-center ownership으로 한쪽만 사용 (MATLAB mergeSubvolumesExact와 동일).

사용법:
  python make_full_enface_bscan.py
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')  # headless
import matplotlib.pyplot as plt
from pathlib import Path

# ============================================================
# Configuration
# ============================================================
ROOT = r'D:\260122'
DATASET_IDS = [2, 4, 5]
VOL = 1
EXPERIMENT_NAME = 'preISOS_lower_loaf_poly33_narrowband_edgecross_refine'

# Geometry (MATLAB 설정과 일치해야 함)
NUM_RESAMP_LINES = 2000    # full x (A-scan 방향)
NUM_SCAN_FRAMES  = 2000    # full y (frame/slow-scan 방향)
NUM_IMG_LINES    = 1112    # subvol x
NUM_IMG_FRAMES   = 1112    # subvol y
SUBDIV_FACTORS   = (2, 2)  # (mx, ny)

# Depth crop (MATLAB imgPixelsStart / numImgPixels)
IMG_PIXELS_START = 67      # MATLAB 1-based
NUM_IMG_PIXELS   = 512     # crop height

# Display
NOISE_FLOOR = 0
DB_RANGE    = 40
BSCAN_SAMPLE_COUNT = 10    # B-scan overlay 저장할 프레임 수
ENFACE_HALF_W      = 2     # en-face: layer depth ± pixel 평균

# 처리할 layer 목록
LAYER_NAMES       = ['ILM', 'NFL', 'ISOS', 'ISOS_fit', 'ISOS_refined', 'ISOS_output', 'RPE']
ENFACE_LAYER_NAMES = ['ISOS', 'ISOS_fit', 'RPE']

# ============================================================
# MAT file loading
# ============================================================

def load_mat(path, variables=None):
    """v5/v7 또는 v7.3 MAT 파일 로드. 자동 감지."""
    import scipy.io as sio
    try:
        kw = dict(squeeze_me=True)
        if variables:
            kw['variable_names'] = variables
        return sio.loadmat(str(path), **kw)
    except NotImplementedError:
        return _load_mat_h5(str(path), variables)


def _load_mat_h5(path, variables=None):
    """v7.3 MAT (HDF5) 파일 로드. h5py 사용."""
    import h5py
    out = {}
    with h5py.File(path, 'r') as f:
        keys = variables if variables else [k for k in f.keys() if not k.startswith('#')]
        for k in keys:
            if k not in f:
                continue
            ds = f[k]
            if not isinstance(ds, h5py.Dataset):
                continue
            data = ds[()]
            # HDF5는 C-order, MATLAB은 Fortran-order → transpose 필요
            if data.ndim >= 2:
                data = data.T
            # compound type (complex)
            if data.dtype.names and 'real' in data.dtype.names:
                data = data['real'] + 1j * data['imag']
            out[k] = np.squeeze(data)
    return out


def load_fringes_frame_h5(path, frame_idx):
    """v7.3 MAT에서 fringes의 특정 y-frame만 부분 로드.
    fringes shape (MATLAB): [z, x, y]
    HDF5 on-disk (transposed): [y, x, z]
    반환: [z, x] numpy array
    """
    import h5py
    with h5py.File(str(path), 'r') as f:
        ds = f['fringes']
        # on-disk shape: (y, x, z)  → ds[frame_idx, :, :] = [x, z]
        frame_data = ds[frame_idx, :, :]  # [x, z]
        frame_data = frame_data.T  # → [z, x]
        if frame_data.dtype.names and 'real' in frame_data.dtype.names:
            frame_data = frame_data['real'] + 1j * frame_data['imag']
    return np.squeeze(frame_data)


def is_hdf5(path):
    """파일이 HDF5(v7.3 MAT) 형식인지 확인."""
    try:
        with open(str(path), 'rb') as f:
            return f.read(4) == b'\x89HDF'
    except Exception:
        return False

# ============================================================
# Geometry
# ============================================================

def compute_subvol_geometry():
    """서브볼륨별 center, range, offset 계산 (Python 0-based)."""
    mx, ny = SUBDIV_FACTORS
    # MATLAB: round(linspace(numImgLines/2, numResampLines-numImgLines/2, mx))
    center_x_m = np.round(np.linspace(
        NUM_IMG_LINES / 2,
        NUM_RESAMP_LINES - NUM_IMG_LINES / 2,
        mx
    )).astype(int)  # MATLAB 1-based
    center_y_m = np.round(np.linspace(
        NUM_IMG_FRAMES / 2,
        NUM_SCAN_FRAMES - NUM_IMG_FRAMES / 2,
        ny
    )).astype(int)

    subvols = []
    for subvol_1based in range(1, mx * ny + 1):
        # MATLAB ind2sub([mx, ny], subvol) → column-major
        idx0 = subvol_1based - 1
        m = idx0 % mx          # x grid index (0-based)
        n = idx0 // mx         # y grid index (0-based)

        cx_m = int(center_x_m[m])  # MATLAB 1-based center x
        cy_m = int(center_y_m[n])

        # MATLAB 1-based range
        x_start_m = cx_m - round(NUM_IMG_LINES / 2) + 1
        y_start_m = cy_m - round(NUM_IMG_FRAMES / 2) + 1

        # Python 0-based
        x0 = x_start_m - 1
        y0 = y_start_m - 1
        x1 = x0 + NUM_IMG_LINES
        y1 = y0 + NUM_IMG_FRAMES

        # canvas clipping
        x0c = max(0, x0)
        y0c = max(0, y0)
        x1c = min(NUM_RESAMP_LINES, x1)
        y1c = min(NUM_SCAN_FRAMES, y1)

        subvols.append({
            'sub': subvol_1based,
            'm': m, 'n': n,
            'cx': cx_m - 1, 'cy': cy_m - 1,  # Python 0-based center
            'x0': x0c, 'x1': x1c,             # global canvas range
            'y0': y0c, 'y1': y1c,
            'lx0': x0c - x0,                  # local offset (clipping 보정)
            'ly0': y0c - y0,
        })

    return subvols


def build_ownership_map(subvols):
    """Nearest-center ownership map (Python 0-based). 값 = subvol 1-based index."""
    owner = np.zeros((NUM_RESAMP_LINES, NUM_SCAN_FRAMES), dtype=np.int8)
    best_dist = np.full((NUM_RESAMP_LINES, NUM_SCAN_FRAMES), np.inf)

    xx, yy = np.meshgrid(np.arange(NUM_RESAMP_LINES),
                          np.arange(NUM_SCAN_FRAMES), indexing='ij')

    for sv in subvols:
        cover = np.zeros_like(owner, dtype=bool)
        cover[sv['x0']:sv['x1'], sv['y0']:sv['y1']] = True

        dist2 = ((xx - sv['cx']).astype(np.float64))**2 + \
                ((yy - sv['cy']).astype(np.float64))**2

        better = cover & (dist2 < best_dist)
        owner[better] = sv['sub']
        best_dist[better] = dist2[better]

    return owner

# ============================================================
# File paths
# ============================================================

def fringes_path(dataset_id, vol, subvol):
    return Path(ROOT) / 'data' / 'raw' / 'fringes' / \
        f'd{dataset_id}_Fringes_vol{vol:02d}_sub{subvol:02d}.mat'


def layers_path(dataset_id, vol, subvol):
    return Path(ROOT) / 'data' / 'experiments' / EXPERIMENT_NAME / 'layers' / \
        f'd{dataset_id}_Int_vol{vol:02d}_sub{subvol:02d}_Layers.mat'


def output_dir(dataset_id):
    d = Path(ROOT) / 'data' / 'experiments' / EXPERIMENT_NAME / \
        'python_output' / f'd{dataset_id}'
    d.mkdir(parents=True, exist_ok=True)
    return d

# ============================================================
# Processing utilities
# ============================================================

def ifft_crop_frame(fringes_frame):
    """fringes 1프레임 [z, x] → IFFT → depth crop → complex image [512, x]."""
    img = np.fft.ifft(fringes_frame, axis=0)
    z0 = max(0, IMG_PIXELS_START - 1)
    z1 = min(img.shape[0], z0 + NUM_IMG_PIXELS)
    return img[z0:z1, :]


def db(mag, eps=1e-12):
    return 20.0 * np.log10(mag + eps)

# ============================================================
# En-face: 서브볼륨별 fringes를 frame-by-frame 처리하여 메모리 절약
# ============================================================

def compute_enface_from_subvols(dataset_id, subvols, owner_map, all_layers):
    """각 서브볼륨의 fringes를 한 프레임씩 IFFT+crop하여
    en-face를 점진적으로 조립한다 (메모리 효율적)."""

    enface = {name: np.zeros((NUM_RESAMP_LINES, NUM_SCAN_FRAMES))
              for name in ENFACE_LAYER_NAMES}
    hw = ENFACE_HALF_W

    for sv in subvols:
        sub = sv['sub']
        fp = fringes_path(dataset_id, VOL, sub)
        if not fp.exists():
            print(f'  WARNING: fringes not found for sub{sub}: {fp}')
            continue

        # 이 서브볼륨의 layer 데이터 로드
        lp = layers_path(dataset_id, VOL, sub)
        if not lp.exists():
            continue
        ly = load_mat(str(lp))

        use_h5 = is_hdf5(fp)
        fringes_full = None
        if not use_h5:
            print(f'  Loading sub{sub} fringes (full, regular MAT)...')
            fr_data = load_mat(str(fp), variables=['fringes'])
            fringes_full = fr_data['fringes']
            print(f'    shape={fringes_full.shape} dtype={fringes_full.dtype}')

        lx0 = sv['lx0']
        ly0 = sv['ly0']
        nx_local = sv['x1'] - sv['x0']
        ny_local = sv['y1'] - sv['y0']

        print(f'  sub{sub}: en-face frame-by-frame ({ny_local} frames)...')

        for local_y in range(NUM_IMG_FRAMES):
            global_y = sv['y0'] + local_y - ly0
            if global_y < sv['y0'] or global_y >= sv['y1']:
                continue

            # ownership: 이 y에서 이 서브볼륨이 소유하는 x 영역
            owned_x = owner_map[sv['x0']:sv['x1'], global_y] == sub
            if not np.any(owned_x):
                continue

            # fringes 1프레임 로드
            if use_h5:
                fr_frame = load_fringes_frame_h5(fp, local_y)
            else:
                fr_frame = fringes_full[:, :, local_y]

            # IFFT + crop
            img_frame = ifft_crop_frame(fr_frame)
            abs_frame = np.abs(img_frame)  # [Nz, 1112]
            Nz = abs_frame.shape[0]

            # 각 en-face layer 처리
            for layer_name in ENFACE_LAYER_NAMES:
                if layer_name not in ly:
                    continue
                surf_col = ly[layer_name][lx0:lx0 + nx_local, local_y]  # [nx_local]

                # vectorized: owned & valid 위치에서 en-face 값 추출
                zc = np.round(surf_col).astype(np.float64)
                valid = owned_x & ~np.isnan(zc) & (zc >= 1) & (zc <= Nz)
                if not np.any(valid):
                    continue

                x_local_idx = np.where(valid)[0]
                zc_int = (zc[x_local_idx] - 1).astype(int)  # MATLAB 1-based → 0-based

                # ± half_w 평균
                total = np.zeros(len(x_local_idx))
                count = np.zeros(len(x_local_idx))
                for dz in range(-hw, hw + 1):
                    zi = zc_int + dz
                    ok = (zi >= 0) & (zi < Nz)
                    total[ok] += abs_frame[zi[ok], lx0 + x_local_idx[ok]]
                    count[ok] += 1.0
                avg = np.where(count > 0, total / count, 0.0)

                global_xs = sv['x0'] + x_local_idx
                enface[layer_name][global_xs, global_y] = avg

            if (local_y + 1) % 200 == 0:
                print(f'    sub{sub}: {local_y + 1}/{NUM_IMG_FRAMES} frames')

        del fringes_full
        print(f'  sub{sub} en-face done')

    return enface

# ============================================================
# B-scan overlay: 특정 y-frame에서 full-width 어셈블
# ============================================================

def assemble_bscan_frame(dataset_id, global_y, subvols, owner_map):
    """global_y 프레임에 대해 2000-폭 B-scan을 조립한다."""
    bscan = np.zeros((NUM_IMG_PIXELS, NUM_RESAMP_LINES))

    for sv in subvols:
        sub = sv['sub']
        if global_y < sv['y0'] or global_y >= sv['y1']:
            continue

        local_y = global_y - sv['y0'] + sv['ly0']
        fp = fringes_path(dataset_id, VOL, sub)
        if not fp.exists():
            continue

        # 1프레임만 로드
        if is_hdf5(fp):
            fr_frame = load_fringes_frame_h5(fp, local_y)
        else:
            fr_data = load_mat(str(fp), variables=['fringes'])
            fr_frame = fr_data['fringes'][:, :, local_y]

        img_frame = ifft_crop_frame(fr_frame)  # [512, 1112]
        abs_frame = np.abs(img_frame)

        lx0 = sv['lx0']
        nx_local = sv['x1'] - sv['x0']
        owned_x = owner_map[sv['x0']:sv['x1'], global_y] == sub

        # 소유 영역만 복사
        bscan[:, sv['x0']:sv['x1']][:, owned_x] = abs_frame[:, lx0:lx0 + nx_local][:, owned_x]

    return bscan

# ============================================================
# Saving
# ============================================================

def save_enface_outputs(enface, dataset_id):
    """En-face TIF + visualization PNG 저장."""
    out = output_dir(dataset_id)

    for layer_name, ef in enface.items():
        ef_db = db(ef)
        ef_u16 = np.clip(ef_db / DB_RANGE * 65535, 0, 65535).astype(np.uint16)

        # TIF (MATLAB과 동일하게 transpose)
        from PIL import Image
        tif_path = out / f'd{dataset_id}_EnFace_{layer_name}_vol{VOL:02d}_full.tif'
        Image.fromarray(ef_u16.T).save(str(tif_path))
        print(f'  TIF: {tif_path}')

        # Visualization PNG
        fig, ax = plt.subplots(1, 1, figsize=(10, 10), dpi=150)
        im = ax.imshow(ef_db.T, cmap='gray',
                       vmin=NOISE_FLOOR, vmax=NOISE_FLOOR + DB_RANGE,
                       origin='upper', aspect='equal')
        ax.set_title(f'En-face {layer_name} | d{dataset_id} vol{VOL:02d} | full 2000x2000')
        ax.set_xlabel('X (A-scan)')
        ax.set_ylabel('Y (Frame)')
        plt.colorbar(im, ax=ax, label='dB')
        png_path = out / f'd{dataset_id}_EnFace_{layer_name}_vol{VOL:02d}_full.png'
        fig.savefig(str(png_path), bbox_inches='tight')
        plt.close(fig)
        print(f'  PNG: {png_path}')


def save_bscan_overlays(dataset_id, subvols, owner_map, merged_layers):
    """B-scan overlay PNG 저장."""
    out = output_dir(dataset_id) / 'bscan'
    out.mkdir(exist_ok=True)

    frame_indices = np.unique(np.round(
        np.linspace(0, NUM_SCAN_FRAMES - 1, BSCAN_SAMPLE_COUNT)
    ).astype(int))

    layer_styles = {
        'ILM':  ('r', '-',  1.2),
        'NFL':  ('g', '-',  1.2),
        'ISOS': ('b', '--', 1.4),
        'RPE':  ('c', '-',  1.5),
    }

    print(f'  Generating {len(frame_indices)} B-scan overlays...')

    for f_idx in frame_indices:
        bscan = assemble_bscan_frame(dataset_id, f_idx, subvols, owner_map)
        bscan_db = db(bscan)

        fig, ax = plt.subplots(1, 1, figsize=(16, 5), dpi=120)
        ax.imshow(bscan_db, cmap='gray',
                  vmin=NOISE_FLOOR, vmax=NOISE_FLOOR + DB_RANGE,
                  origin='upper', aspect='auto')

        x = np.arange(NUM_RESAMP_LINES)

        for lname, (color, style, lw) in layer_styles.items():
            if lname not in merged_layers:
                continue
            layer_line = merged_layers[lname][:, f_idx]
            valid = ~np.isnan(layer_line)
            # MATLAB 1-based depth → cropped 이미지 기준 Python 0-based
            layer_py = layer_line - 1
            ax.plot(x[valid], layer_py[valid],
                    color=color, linestyle=style, linewidth=lw, label=lname)

        ax.legend(loc='upper right', fontsize=7)
        ax.set_title(f'd{dataset_id} | Vol{VOL} | Frame {f_idx + 1}/{NUM_SCAN_FRAMES} (full 2000-wide)')
        ax.set_xlabel('A-scan X')
        ax.set_ylabel('Depth (px, cropped)')
        ax.set_xlim(0, NUM_RESAMP_LINES)

        bscan_path = out / f'd{dataset_id}_Bscan_vol{VOL:02d}_frame{f_idx + 1:04d}_full.png'
        fig.savefig(str(bscan_path), bbox_inches='tight')
        plt.close(fig)

        print(f'    frame {f_idx + 1}/{NUM_SCAN_FRAMES} saved')

# ============================================================
# Merge segmentation layers
# ============================================================

def merge_all_layers(dataset_id, subvols, owner_map):
    """4개 서브볼륨 layer를 2000×2000 canvas에 merge."""
    merged = {}

    for sv in subvols:
        sub = sv['sub']
        lp = layers_path(dataset_id, VOL, sub)
        if not lp.exists():
            print(f'  WARNING: layers not found sub{sub}: {lp}')
            continue

        ly = load_mat(str(lp))

        lx0 = sv['lx0']
        ly0 = sv['ly0']
        nx = sv['x1'] - sv['x0']
        ny = sv['y1'] - sv['y0']

        local_owner = owner_map[sv['x0']:sv['x1'], sv['y0']:sv['y1']] == sub

        for name in LAYER_NAMES:
            if name not in ly:
                continue
            if name not in merged:
                merged[name] = np.full((NUM_RESAMP_LINES, NUM_SCAN_FRAMES), np.nan)

            local_data = ly[name][lx0:lx0 + nx, ly0:ly0 + ny]
            merged[name][sv['x0']:sv['x1'], sv['y0']:sv['y1']] = np.where(
                local_owner, local_data,
                merged[name][sv['x0']:sv['x1'], sv['y0']:sv['y1']]
            )

        print(f'  sub{sub} layers merged')

    return merged

# ============================================================
# Main
# ============================================================

def process_dataset(dataset_id):
    print(f'\n{"=" * 60}')
    print(f'Dataset d{dataset_id} | vol {VOL}')
    print(f'Experiment: {EXPERIMENT_NAME}')
    print(f'{"=" * 60}')

    subvols = compute_subvol_geometry()
    owner_map = build_ownership_map(subvols)

    # 서브볼륨 geometry 출력
    print('\nSubvolume geometry (Python 0-based):')
    for sv in subvols:
        print(f'  sub{sv["sub"]}: x=[{sv["x0"]},{sv["x1"]})  '
              f'y=[{sv["y0"]},{sv["y1"]})  center=({sv["cx"]},{sv["cy"]})')

    # Step 1: 세그멘테이션 merge
    print('\n[1/3] Merging segmentation layers...')
    merged_layers = merge_all_layers(dataset_id, subvols, owner_map)
    print(f'  Merged layers: {list(merged_layers.keys())}')

    # Step 2: En-face 생성
    print('\n[2/3] Computing en-face images...')
    enface = compute_enface_from_subvols(dataset_id, subvols, owner_map, merged_layers)
    save_enface_outputs(enface, dataset_id)

    # Step 3: B-scan overlay 생성
    print('\n[3/3] Generating B-scan overlays...')
    save_bscan_overlays(dataset_id, subvols, owner_map, merged_layers)

    print(f'\nDataset d{dataset_id} complete.')
    print(f'Output: {output_dir(dataset_id)}')


if __name__ == '__main__':
    for did in DATASET_IDS:
        process_dataset(did)
    print('\nAll done.')
