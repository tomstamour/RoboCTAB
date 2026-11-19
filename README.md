# RoboCTAB - Automated DNA Extraction Protocol

An automated CTAB (Cetyltrimethylammonium Bromide) DNA extraction protocol designed for Opentrons liquid handling robots. This protocol automates the traditional manual CTAB DNA extraction method, adapted from Doyle & Doyle (1987), enabling high-throughput and reproducible DNA extraction from plant tissues.

**Read the full method article here:** https://www.mdpi.com/2223-7747/14/15/2263

## Key Features

- **Multi-plate Processing**: Handle 1 to 4 sample plates (96-well format) in a single run
- **Flexible Mixing Options**: Choose between pipette mixing, bubble mixing, or no mixing for chloroform step
- **Automatic Reagent Calculation**: Built-in calculations for all reagents based on sample number
- **Configurable Parameters**: Easy customization of volumes, labware, and processing options
- **Time Estimation**: Automatic calculation of protocol duration for key steps

## Requirements

- Opentrons Robot
- P300 Multi-Channel Pipette
- 1.2ml Deep-well plates (96-well format) for samples
- 300µL tip racks (filtered or non-filtered)
- Reservoirs (minimum 200ml capacity)
- Centrifuge capable of 6000 rpm
- INcubator or water bath set to 65°C

## Configuration

1. Download the `RoboCTAB.py` file to your Opentrons protocols folder
2. Before running the protocol, modify the configuration parameters in lines 6-23 of `RoboCTAB.py`
3. Load the protocol in the Opentrons App
4. Verify all labware definitions are recognized

### Protocol Execution

The protocol consists of several main steps:

1. **TE Buffer Addition** - Initial buffer dispensing to samples
2. **Tissue Grinding** - Manual grinding using tissue lyser
3. **Extraction Buffer Addition** - Hot extraction buffer dispensing
4. **Incubation** - 30 to 60 minutes at 65°C
5. **Chloroform Extraction** - Organic phase separation with mixing
6. **Centrifugation** - Phase separation 
7. **Supernatant Transfer** - Aqueous phase collection
8. **Isopropanol Precipitation** - DNA precipitation
9. **Isopropanol Wash** - Pellet washing
10. **Ethanol Wash** - Final washing step
11. **Drying** - Ethanol evaporation
12. **Elution** - DNA resuspension in elution buffer

## RoboCTAB ChloroFree (chloroform-free version)

`RoboCTAB_ChloroFree_1.py` (OT-2, API level 2.22) is a chloroform-free version of RoboCTAB. The chloroform/isoamyl alcohol extraction is replaced by an SDS/CTAB precipitation. All settings are **runtime parameters** chosen in the Opentrons App when you set up the run, so there is nothing to edit in the file.

### Workflow

1. **Tris Buffer Addition (optional)** - Set the Tris buffer volume to 0 to skip this step
2. **Tissue Grinding** - Manual grinding using tissue lyser
3. **CTAB Extraction Buffer Addition** - 295 µL in a single dispense
4. **Incubation** - 60 minutes at 65°C
5. **SDS Addition** - 30 µL of 10% SDS, then seal and vortex the plates
6. **Centrifugation** - 6000 rpm for 15 min at room temperature. Tissue debris pellets at the bottom of the tube and SDS/CTAB forms a semi-solid layer at the surface
7. **Supernatant Transfer** - Default 250 µL, aspirated below the surface layer, toward the sidewall of the tube
8. **Isopropanol Precipitation** - Default 200 µL, then 20 minutes (or longer) at -20°C
9. **Ethanol Wash, Drying and Elution** - Same as the original protocol

### Parameters set in the Opentrons App

- Sample columns of each plate (1 to 4 plates)
- Tris buffer, supernatant transfer, isopropanol and elution buffer volumes
- Supernatant aspiration height (default 4 mm above the bottom of the tube). Check that the tip stays above the pellet with your samples
- Reservoir aspiration height, tip rack, plates and reservoir labware
- Whether the robot pipettes off the isopropanol and the ethanol

A single reservoir site is used for every liquid, and the robot tells you when to swap reservoirs. Upload the custom labware definitions to the Opentrons App before importing the protocol.

## Citation

This automated protocol is based on the CTAB DNA extraction method originally described by:

Doyle, J.J. and Doyle, J.L. (1987). A rapid DNA isolation procedure for small quantities of fresh leaf tissue. *Phytochemical Bulletin*, 19, 11-15.


**Please cite this automated method as follow:**
---
***"Recent advances in robotic DNA extraction have improved throughput for large-scale genotyping studies (Boucher St-Amour et al., 2025)."***

## Contact

For questions, issues, or contributions, please contact:
tomstamour@hotmail.com

---

*This protocol was developed for research purposes. Users are responsible for validation and optimization for their specific applications.
