"""
Output file writing for Tomator simulations.

Writes simulation results to CSV files compatible with the
C++ Tomator1D output format for comparison and post-processing.
"""

import os
import csv
from datetime import datetime
from typing import Optional
import numpy as np

from ..species import PlasmaState
from ..reactions.add_diagnostics import compute_diagnostics
from ..reactions.collisions import compute_sources_from_state


def write_csv_output(
    state: PlasmaState,
    t: float,
    radial_positions: np.ndarray,
    output_dir: str,
    filename: Optional[str] = None,
    append: bool = True,
    transport_data: Optional[dict] = None,
    power_data: Optional[np.ndarray] = None,
    dt_data: Optional[dict] = None,
    reaction_flags: Optional[dict] = None
) -> str:
    """
    Write current state to CSV file.
    
    Creates output compatible with C++ Tomator1D format:
    tmain, RadialPositions, ne, Ee, Te, nH, EH, TH, nHi, EHi, THi, ...
    
    Parameters
    ----------
    state : PlasmaState
        Current plasma state.
    t : float
        Current time [s].
    radial_positions : np.ndarray
        Radial positions [m].
    output_dir : str
        Output directory path.
    filename : str, optional
        Specific filename. If None, auto-generated with timestamp.
    append : bool
        If True, append to existing file. If False, overwrite.
    transport_data : dict, optional
        Dictionary with 'D' and 'V' arrays for diffusion and advection.
        Keys can be species names (e.g., 'Hi', 'e') or just 'D', 'V' for common values.
    power_data : np.ndarray, optional
        RF power deposition profile [eV/m³/s].
    dt_data : dict, optional
        Dictionary with timestep limit profiles:
        - 'dt_collision': per-cell collision timestep limit [s]
        - 'dt_ion_diff': per-cell ion diffusion timestep limit [s]
        - 'dt_neutral_diff': per-cell neutral diffusion timestep limit [s]
        - 'dt_charged_total': per-cell optimal dt from actual charged particle changes [s]
        - 'dt_neutral_total': per-cell optimal dt from actual neutral particle changes [s]
    reaction_flags : dict, optional
        Solver parameters and reaction flags used for diagnostics.

    Returns
    -------
    filepath : str
        Path to written file.
    """
    # Create output directory if needed
    os.makedirs(output_dir, exist_ok=True)
    
    # Generate filename if not provided
    if filename is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        filename = f"Res_{timestamp}.csv"
    
    filepath = os.path.join(output_dir, filename)
    
    # Build header and data
    header = ['t', 'R']
    data_columns = [
        np.full(len(radial_positions), t),
        radial_positions
    ]
    
    # Add species data
    for name in ['e', 'H', 'Hi', 'HeI', 'HeII', 'HeIII', 'H2', 'H2i', 'H3i']:
        if name in state.species:
            species = state.species[name]
            n = species.n.x.array
            E = species.E.x.array
            T = species.T
            
            header.extend([f'n{name}', f'E{name}', f'T{name}'])
            data_columns.extend([n, E, T])

    # ============================================================
    # Additional plasma diagnostics
    # ============================================================

    required_species = [
        'e', 'H', 'Hi',
        'H2', 'H2i', 'H3i'
    ]

    if all(name in state.species for name in required_species):
        diagnostics = compute_diagnostics(
            ne=state.species['e'].n.x.array,
            Te=state.species['e'].T,

            nH=state.species['H'].n.x.array,
            TH=state.species['H'].T,

            nHi=state.species['Hi'].n.x.array,
            THi=state.species['Hi'].T,

            nH2=state.species['H2'].n.x.array,
            TH2=state.species['H2'].T,

            nH2i=state.species['H2i'].n.x.array,
            TH2i=state.species['H2i'].T,

            nH3i=state.species['H3i'].n.x.array,
            TH3i=state.species['H3i'].T,
            reaction_flags=reaction_flags,
            nHeI=state.species['HeI'].n.x.array if 'HeI' in state.species else None,
            nHeII=state.species['HeII'].n.x.array if 'HeII' in state.species else None,
        )

       
        # Independent audit: recompute ionization rates at the current output state.
        # This evaluation does not modify the solver RHS or evolution equations.
        # The solver RHS and all original evolution equations remain unchanged.
        if reaction_flags is None:
            raise ValueError('Ionization verification requires solver params as reaction_flags')
        
        captured = {}

        _, dE_current, _ = compute_sources_from_state(
            state,
            reaction_flags,
            ionization_collector=captured
        )

        # Current-time electron collision-energy source
        EV_TO_J = 1.602176634e-19
        ENERGY_FACTOR = 1.5

        if 'e' in dE_current:
            diagnostics['SEcoll_e'] = (
                ENERGY_FACTOR
                * dE_current['e']
                * EV_TO_J
            )
        channel_map = {
            'e_H': 'Sion_H',
            'e_H2': 'Sion_H2',
            'e_H2_dision': 'Sion_H2_dis',
            'Hi_H': 'Sion_HiH',
            'Hi_H2': 'Sion_HiH2',
            'Hi_HeI': 'Sion_HiHeI',
            'e_HeI': 'Sion_HeI',
            'e_HeII': 'Sion_HeII',
        }
        total = np.zeros_like(diagnostics['Sion_all'], dtype=float)
        electron_neutral = np.zeros_like(total)
        for source_key, diagnostic_key in channel_map.items():
            solver_rate = np.asarray(captured.get(source_key, np.zeros_like(total)))
            if solver_rate.shape != total.shape:
                raise ValueError(f'Unexpected shape for {source_key}: {solver_rate.shape}')
            total += solver_rate
            if source_key in ('e_H', 'e_H2', 'e_H2_dision'):
                electron_neutral += solver_rate
            diagnostics['Audit_solver_' + source_key] = solver_rate
            diag_rate = np.asarray(diagnostics[diagnostic_key])
            diagnostics['Audit_diff_' + source_key] = solver_rate - diag_rate
        diagnostics['Audit_solver_Sion_all'] = total
        diagnostics['Audit_solver_Sion_en'] = electron_neutral
        diagnostics['Audit_diff_Sion_all'] = total - diagnostics['Sion_all']
        diagnostics['Audit_diff_Sion_en'] = electron_neutral - diagnostics['Sion_e_total']
        # Do not silently claim agreement. A nonzero difference is preserved in CSV.
        max_rel = np.max(np.abs(total - diagnostics['Sion_all']) /
                         np.maximum(np.abs(total), 1e-100))
        if max_rel > 1e-6:
            print(f'WARNING: solver/diagnostic ionization mismatch at t={t:.6g}s: '
                  f'max relative difference = {max_rel:.3e}')

        for key, value in diagnostics.items():
            header.append(key)
            data_columns.append(value)

    
 

       


    
    # Add transport data (D, V) if provided
    if transport_data is not None:
        # Add ion D, V (common for all ions)
        if 'D' in transport_data:
            header.append('D')
            data_columns.append(transport_data['D'])
        if 'V' in transport_data:
            header.append('V')
            data_columns.append(transport_data['V'])
        # Add neutral-specific diffusion coefficients
        for neutral_name in ['H', 'H2', 'HeI']:
            key = f'D_{neutral_name}'
            if key in transport_data:
                header.append(key)
                data_columns.append(transport_data[key])
    
    # Add coupled power if provided
    if power_data is not None:
        header.append('PRFe')
        data_columns.append(power_data)

    # Add timestep limit profiles if provided
    if dt_data is not None:
        if 'dt_collision' in dt_data:
            header.append('dt_collision')
            data_columns.append(dt_data['dt_collision'])
        if 'dt_ion_diff' in dt_data:
            header.append('dt_ion_diff')
            data_columns.append(dt_data['dt_ion_diff'])
        if 'dt_neutral_diff' in dt_data:
            header.append('dt_neutral_diff')
            data_columns.append(dt_data['dt_neutral_diff'])
        if 'dt_charged_total' in dt_data:
            header.append('dt_charged_total')
            data_columns.append(dt_data['dt_charged_total'])
        if 'dt_neutral_total' in dt_data:
            header.append('dt_neutral_total')
            data_columns.append(dt_data['dt_neutral_total'])
    
    # Stack data
    data = np.column_stack(data_columns)
    
    # Determine write mode
    file_exists = os.path.exists(filepath)
    mode = 'a' if append and file_exists else 'w'
    write_header = (mode == 'w')
    
    # Write CSV
    with open(filepath, mode, newline='') as f:
        writer = csv.writer(f)
        if write_header:
            writer.writerow(header)
        writer.writerows(data)
    
    return filepath


def write_time_series(
    state: PlasmaState,
    t: float,
    output_file: str,
    radial_index: int = None,
    append: bool = True
) -> None:
    """
    Write time series data at a specific radial location.
    
    Parameters
    ----------
    state : PlasmaState
        Current plasma state.
    t : float
        Current time [s].
    output_file : str
        Output file path.
    radial_index : int, optional
        Radial mesh index to extract. If None, uses center.
    append : bool
        Append to existing file (True) or overwrite (False).
    """
    # Get radial index (default: center)
    nmesh = len(state.electrons.n.x.array)
    if radial_index is None:
        radial_index = nmesh // 2
    
    # Build header
    header = ['t']
    values = [t]
    
    for name in ['e', 'H', 'Hi', 'HeI', 'HeII', 'HeIII']:
        if name in state.species:
            species = state.species[name]
            header.extend([f'n{name}', f'T{name}'])
            values.extend([
                species.n.x.array[radial_index],
                species.T[radial_index]
            ])
    
    # Write
    mode = 'a' if append and os.path.exists(output_file) else 'w'
    write_header = (mode == 'w')
    
    with open(output_file, mode, newline='') as f:
        writer = csv.writer(f)
        if write_header:
            writer.writerow(header)
        writer.writerow(values)


def write_snapshot(
    state: PlasmaState,
    t: float,
    radial_positions: np.ndarray,
    output_dir: str,
     reaction_flags: Optional[dict] = None
) -> str:
    """
    Write a complete snapshot of the simulation state.
    
    Creates a detailed output file with all species data.
    
    Parameters
    ----------
    state : PlasmaState
        Current plasma state.
    t : float
        Current time [s].
    radial_positions : np.ndarray
        Radial positions [m].
    output_dir : str
        Output directory path.
    reaction_flags : dict, optional
        Solver parameters for diagnostics.    
    Returns
    -------
    filepath : str
        Path to written file.
    """
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    filename = f"snapshot_t{t:.6e}_{timestamp}.csv"
     
    return write_csv_output(
        state,
        t,
        radial_positions,
        output_dir,
        filename=filename,
        reaction_flags=reaction_flags
    )

class OutputManager:
    """
    Manager for simulation output with configurable intervals.
    
    Attributes
    ----------
    output_dir : str
        Output directory.
    save_interval : float
        Time interval between saves [s].
    last_save_time : float
        Time of last save.
    """
    
    def __init__(
        self,
        output_dir: str,
        save_interval: float = 1e-4,
        radial_positions: np.ndarray = None,
        reaction_flags: Optional[dict] = None
    ):
        """
        Initialize output manager.
        
        Parameters
        ----------
        output_dir : str
            Output directory path.
        save_interval : float
            Time interval between saves [s].
        radial_positions : np.ndarray, optional
            Radial positions array.
        """
        self.output_dir = output_dir
        self.save_interval = save_interval
        self.radial_positions = radial_positions
        self.reaction_flags = reaction_flags
        self.last_save_time = -save_interval  # Ensure first step is saved
        
        # Create output directory
        os.makedirs(output_dir, exist_ok=True)
        
        # Time series file
        self.time_series_file = os.path.join(output_dir, "time_series.csv")
        self.time_series_initialized = False
    
    def should_save(self, t: float) -> bool:
        """Check if we should save at current time."""
        return (t - self.last_save_time) >= self.save_interval
    
    def save(self, state: PlasmaState, t: float) -> None:
        """
        Save current state if interval has passed.
        
        Parameters
        ----------
        state : PlasmaState
            Current plasma state.
        t : float
            Current time [s].
        """
        if not self.should_save(t):
            return
        
        # Save full profile
        if self.radial_positions is not None:
            write_csv_output(
                state,
                t,
                self.radial_positions,
                self.output_dir,
                reaction_flags=self.reaction_flags
            )
                 

        # Save time series
        write_time_series(
            state, t, self.time_series_file,
            append=self.time_series_initialized
        )
        self.time_series_initialized = True
        
        self.last_save_time = t
    
    def save_final(self, state: PlasmaState, t: float) -> None:
        """
        Save final state regardless of interval.
        
        Parameters
        ----------
        state : PlasmaState
            Final plasma state.
        t : float
            Final time [s].
        """
        if self.radial_positions is not None:
            filepath = write_snapshot(
                state,
                t,
                self.radial_positions,
                self.output_dir,
                reaction_flags=self.reaction_flags
            )
            print(f"Final snapshot saved: {filepath}")
