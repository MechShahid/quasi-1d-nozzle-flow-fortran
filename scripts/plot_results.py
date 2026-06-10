from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results'
FIGURES = ROOT / 'figures'
FIGURES.mkdir(exist_ok=True)

COLUMNS = ['x', 'area', 'rho', 'velocity', 'temperature', 'pressure', 'energy']


def read_dat(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep=r'\s+', skiprows=3, names=COLUMNS)


def save_csv_copy(dat_name: str) -> pd.DataFrame:
    df = read_dat(RESULTS / dat_name)
    df.to_csv(RESULTS / dat_name.replace('.dat', '.csv'), index=False)
    return df


def save_line(fig_name, title, xlabel, ylabel, curves, ylim=None):
    plt.figure(figsize=(8, 5))
    for label, df, column in curves:
        plt.plot(df['x'], df[column], linewidth=2.0, label=label)
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.grid(True, alpha=0.30)
    if len(curves) > 1:
        plt.legend()
    if ylim is not None:
        plt.ylim(*ylim)
    plt.tight_layout()
    plt.savefig(FIGURES / fig_name, dpi=200)
    plt.close()


def main():
    mac = save_csv_copy('maccormack_n31.dat')
    upw = save_csv_copy('upwind_n101.dat')
    qui = save_csv_copy('quick_n101.dat')
    shock = save_csv_copy('upwind_shock_n101.dat')

    save_line(
        'area_distribution.png',
        'Quasi-1D nozzle area distribution',
        'x', 'Area, A(x)',
        [('Area', mac, 'area')]
    )

    schemes = [('MacCormack', mac), ('First-order upwind', upw), ('QUICK-type', qui)]
    for column, ylabel, fname in [
        ('pressure', 'Pressure, p', 'pressure_comparison.png'),
        ('rho', 'Density, rho', 'density_comparison.png'),
        ('temperature', 'Temperature, T', 'temperature_comparison.png'),
        ('velocity', 'Velocity, V', 'velocity_comparison.png'),
    ]:
        save_line(
            fname,
            f'Nozzle-flow {column} comparison',
            'x', ylabel,
            [(name, df, column) for name, df in schemes]
        )

    for column, ylabel, fname in [
        ('pressure', 'Pressure, p', 'shock_pressure_upwind.png'),
        ('rho', 'Density, rho', 'shock_density_upwind.png'),
        ('temperature', 'Temperature, T', 'shock_temperature_upwind.png'),
        ('velocity', 'Velocity, V', 'shock_velocity_upwind.png'),
    ]:
        save_line(
            fname,
            f'Shock-containing upwind case: {column}',
            'x', ylabel,
            [('First-order upwind shock case', shock, column)]
        )

    throat = mac.iloc[(mac['x'] - 1.5).abs().argmin()]
    with open(RESULTS / 'maccormack_throat_validation.txt', 'w') as f:
        f.write('MacCormack throat validation at x = 1.5\n')
        for key in ['x', 'area', 'rho', 'velocity', 'temperature', 'pressure']:
            f.write(f'{key}: {throat[key]:.6f}\n')


if __name__ == '__main__':
    main()
