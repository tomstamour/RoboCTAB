# RoboCTAB ChloroFree DNA extraction protocol for the OT-2 robot from Opentrons.
# Chloroform-free variant of RoboCTAB v2.0: the chloroform/isoamyl phase separation is replaced by an
# SDS/CTAB precipitation (10% SDS added after the CTAB incubation, then centrifugation: tissue debris
# pellets at the bottom of the tube and SDS/CTAB forms a semi-solid layer at the surface).
# Read the full method article of the original RoboCTAB here: https://doi.org/10.3390/plants14152263
# This is an automated version of the CTAB DNA extraction method, adapted from J. J., and J. L. Doyle. (1987).
# For the automated RoboCTAB implementation, please cite: "Recent advances in robotic DNA extraction have improved throughput for large-scale genotyping studies (Boucher St-Amour et al., 2025)."
# Find more information about this code or download the latest version here: https://github.com/tomstamour/RoboCTAB/

####################################################################################################
# All the values that used to be edited here by hand are RUNTIME PARAMETERS. Set them from the
# Opentrons app when you set up the run -- there is nothing to edit in this file. See the
# add_parameters() function below for the full list, the defaults and the accepted ranges.
#
# Deck (1 to 8 samples plates):
#   - Steps dispensing from the reservoir: samples (or final) plate k on site k, the reservoir on
#     site 9 and "tiprack_9" on site 11.
#   - Supernatant transfer: batches of up to 3 plates. Samples plates on sites 1, 2, 3, their final
#     plates on sites 4, 5, 6 and their transfer tip racks on sites 7, 8, 9 (pairs 1-4-7, 2-5-8 and
#     3-6-9). Plates 1-3 first, then plates 4-6, then plates 7-8.
#
# "Start at step" parameter: the run does the selected step and every step after it.
#   1 - Tris grinding buffer (+ grinding, spin down)    5 - Isopropanol (+ -20C, centrifugation, pour off)
#   2 - CTAB Extraction buffer (+ incubation)           6 - Ethanol 70% (+ centrifugation, pour off, evaporation)
#   3 - 10% SDS (+ vortex, centrifugation)              7 - Elution buffer
#   4 - Supernatant transfer
# The starting deck shown in the app follows the selected step (samples plates for steps 1-3,
# transfer batch 1 for step 4, final plates for steps 5-7).
#
# Tip usage: "tiprack_9" gives one new tip per reagent step that runs, taken in order from column 1
# (A1, A2, ...): Tris buffer (only when the Tris volume is above 0), CTAB buffer, 10% SDS,
# Isopropanol, Ethanol 70% and Elution buffer. Each of these tips goes to the trash after its step. Every sample column has its own tip in
# its plate's transfer tip rack for the supernatant transfer; that tip is put back in its slot
# afterwards (empty the transfer tip racks at the end of the run).
# The isopropanol and the ethanol are always poured off by hand.
####################################################################################################


# Running the Opentrons API
from opentrons import protocol_api
from opentrons import types

metadata = {
    'protocolName': 'RoboCTAB ChloroFree -- v3.1 --',
    'author': 'Boucher St-Amour et al.',
    'description': (
        'Chloroform-free automated CTAB DNA extraction for 1 to 8 x 96-well plates. '
        'After the CTAB incubation, 30uL of 10% SDS is added to each sample; the plates are sealed, '
        'vortexed and centrifuged (tissue debris pellets at the bottom and SDS/CTAB forms a '
        'semi-solid layer at the surface). The supernatant is then transferred to clean plates by '
        'aspirating below the surface layer, near the sidewall, and the DNA is precipitated with '
        'isopropanol, washed with 70% ethanol and resuspended in elution buffer. A single reservoir '
        'site (9) is used for every liquid. The run can start at any of the 7 steps.'
    ),
}

requirements = {'robotType': 'OT-2', 'apiLevel': '2.22'}


def add_parameters(parameters):
    """The values the user sets in the Opentrons app before starting the run.

    Opentrons caps these strings: display_name <= 30 characters, description <= 100 characters,
    choice display_name <= 30 characters and unit <= 10 characters.
    """

    # ---- Where the run starts --------------------------------------------------------------------
    # The run does the selected step and every step after it. Each step covers its reservoir setup,
    # its dispensing and the manual work that follows it, up to the next step's setup.
    parameters.add_int(
        variable_name='start_step',
        display_name='Start at step',
        description='The run does this step and every step after it (1 = full extraction).',
        default=1,
        choices=[
            {'display_name': '1 - Tris grinding buffer', 'value': 1},
            {'display_name': '2 - Extraction buffer (CTAB)', 'value': 2},
            {'display_name': '3 - SDS addition', 'value': 3},
            {'display_name': '4 - Supernatant transfer', 'value': 4},
            {'display_name': '5 - Isopropanol addition', 'value': 5},
            {'display_name': '6 - Ethanol addition', 'value': 6},
            {'display_name': '7 - Elution buffer (EB)', 'value': 7},
        ],
    )

    # ---- Which columns hold samples, per plate --------------------------------------------------
    # 0 means "this plate is not used". The plates must be filled in order: plate 1 before plate 2,
    # and so on. run() rejects out-of-order and inconsistent combinations before the run starts.
    column_choices = [{'display_name': str(n), 'value': n} for n in range(0, 13)]

    for plate_number, (first_default, last_default) in enumerate(
            [(1, 12), (1, 12)] + [(0, 0)] * 6, start=1):

        parameters.add_int(
            variable_name=f'first_column_plate_{plate_number}',
            display_name=f'Plate {plate_number} - first column',
            description=f'First column of plate {plate_number} holding samples (0 = plate unused).',
            default=first_default,
            choices=column_choices,
        )
        parameters.add_int(
            variable_name=f'last_column_plate_{plate_number}',
            display_name=f'Plate {plate_number} - last column',
            description=f'Last column of plate {plate_number} holding samples (0 = plate unused).',
            default=last_default,
            choices=column_choices,
        )

    # ---- Volumes -------------------------------------------------------------------------------
    parameters.add_int(
        variable_name='grinding_volume',
        display_name='Tris buffer volume',
        description='Volume of Tris buffer used to grind the samples (0 = step skipped).',
        default=0,
        # 0 skips the Tris buffer step. Values between 1 and 9 are rejected in run().
        minimum=0,
        maximum=150,
        unit='uL',
    )

    parameters.add_int(
        variable_name='supernatant_volume',
        display_name='Supernatant transfer volume',
        description='Volume of supernatant transferred to the clean plates (one pass per column).',
        default=250,
        # 280uL + the 10uL air gap is the most a single p300 pass can hold.
        minimum=50,
        maximum=280,
        unit='uL',
    )

    parameters.add_int(
        variable_name='isopropanol_volume',
        display_name='Isopropanol volume',
        description='Volume of cold isopropanol added to the transferred supernatant.',
        default=200,
        minimum=100,
        maximum=295,
        unit='uL',
    )

    parameters.add_int(
        variable_name='elution_buffer_volume',
        display_name='Elution buffer volume',
        description='Volume of Elution buffer used to resuspend your DNA after isolation.',
        default=40,
        minimum=10,
        maximum=150,
        unit='uL',
    )

    # ---- Heights -------------------------------------------------------------------------------
    parameters.add_float(
        variable_name='reservoir_aspiration_height',
        display_name='Reservoir aspiration height',
        description='Tip height above the reservoir floor for EVERY aspiration in a reservoir.',
        default=2.0,
        minimum=0.5,
        maximum=20.0,
        unit='mm',
    )

    parameters.add_float(
        variable_name='supernatant_aspiration_height',
        display_name='Supernatant aspiration height',
        description='Tip height above the tube bottom for the supernatant: above pellet, under the layer.',
        default=5.0,
        minimum=1.0,
        maximum=20.0,
        unit='mm',
    )

    # ---- Labware -------------------------------------------------------------------------------
    # The custom definitions have to be uploaded to your Opentrons app, otherwise analysis fails.
    plate_choices = [
        {'display_name': 'T110-4V', 'value': 'simport_96_wellplate_1000ul'},
        {'display_name': 'Simport VWR 1.2 mL', 'value': '1.2ml_simport_vwr_t1102_96well'},
        {'display_name': 'Axygen mini-tube 1.32 mL',
         'value': '3axygen96wellminitubesystemcorning_96_wellplate_1320ul'},
    ]

    parameters.add_str(
        variable_name='tipsbox',
        display_name='Tip rack',
        description='Your tip rack labware (300 uL without filters needed).',
        default='vwrbox_96_tiprack_300ul',
        choices=[
            {'display_name': 'VWR box 300 uL', 'value': 'vwrbox_96_tiprack_300ul'},
            {'display_name': 'VWR non-filtered 300 uL', 'value': 'vwrnonfiltered_96_tiprack_300ul'},
            {'display_name': 'Opentrons 300 uL', 'value': 'opentrons_96_tiprack_300ul'},
        ],
    )

    parameters.add_str(
        variable_name='samples_plate_type',
        display_name='Samples plate',
        description='Plate the samples were collected in. Optimized for 1.2ml 96-well plates.',
        default='simport_96_wellplate_1000ul',
        choices=plate_choices,
    )

    parameters.add_str(
        variable_name='final_plate_type',
        display_name='Final plate',
        description='Plate the supernatant (DNA) is transfered to. Optimized for 1.2ml plates.',
        default='simport_96_wellplate_1000ul',
        choices=plate_choices,
    )

    parameters.add_str(
        variable_name='reservoir_type',
        display_name='Reservoir',
        description='Reservoir on site 9 for every liquid (Tris, CTAB, SDS, IPA, EtOH, EB). Min. 290ml.',
        default='axygen_1_reservoir_300000ul',
        choices=[
            {'display_name': 'Axygen 300 mL', 'value': 'axygen_1_reservoir_300000ul'},
            {'display_name': 'Agilent 290 mL', 'value': 'agilent_1_reservoir_290ml'},
        ],
    )


def run(ctx):

    # Runtime parameters only exist inside run(). Rebinding them to locals keeps every function
    # below (and its closure) readable.
    start_step = ctx.params.start_step

    first_column_plate_1 = ctx.params.first_column_plate_1
    last_column_plate_1 = ctx.params.last_column_plate_1
    first_column_plate_2 = ctx.params.first_column_plate_2
    last_column_plate_2 = ctx.params.last_column_plate_2
    first_column_plate_3 = ctx.params.first_column_plate_3
    last_column_plate_3 = ctx.params.last_column_plate_3
    first_column_plate_4 = ctx.params.first_column_plate_4
    last_column_plate_4 = ctx.params.last_column_plate_4
    first_column_plate_5 = ctx.params.first_column_plate_5
    last_column_plate_5 = ctx.params.last_column_plate_5
    first_column_plate_6 = ctx.params.first_column_plate_6
    last_column_plate_6 = ctx.params.last_column_plate_6
    first_column_plate_7 = ctx.params.first_column_plate_7
    last_column_plate_7 = ctx.params.last_column_plate_7
    first_column_plate_8 = ctx.params.first_column_plate_8
    last_column_plate_8 = ctx.params.last_column_plate_8

    grinding_volume = ctx.params.grinding_volume
    supernatant_volume = ctx.params.supernatant_volume
    isopropanol_volume = ctx.params.isopropanol_volume
    elution_buffer_volume = ctx.params.elution_buffer_volume

    # Tip height used for EVERY aspiration performed inside a "reservoir_type" labware, so the tips
    # always sit at that distance from the bottom of the reservoir when aspirating.
    reservoir_aspiration_height = ctx.params.reservoir_aspiration_height

    # Height (mm above the tube bottom) at which the supernatant is aspirated. It has to be above
    # the tissue debris pellet and below the liquid level left once the supernatant is drawn.
    supernatant_aspiration_height = ctx.params.supernatant_aspiration_height

    tipsbox = ctx.params.tipsbox
    samples_plate_type = ctx.params.samples_plate_type
    final_plate_type = ctx.params.final_plate_type
    reservoir_type = ctx.params.reservoir_type

    # Fixed volumes of the ChloroFree method
    ctab_volume = 295                # CTAB extraction buffer, single dispense + 5uL air gap
    sds_volume = 30                  # 10% SDS added after the CTAB incubation

    # The supernatant is aspirated toward the sidewall, this far (mm) from the center of the tube,
    # to stay away from the pellet sitting at the center of the round bottom.
    SUPERNATANT_X_OFFSET = 0.5

    # Validating the column selection. The Opentrons app re-analyses the protocol as soon as the
    # parameters change, so a bad combination is reported before the run can be started.
    plate_columns = [
        (first_column_plate_1, last_column_plate_1),
        (first_column_plate_2, last_column_plate_2),
        (first_column_plate_3, last_column_plate_3),
        (first_column_plate_4, last_column_plate_4),
        (first_column_plate_5, last_column_plate_5),
        (first_column_plate_6, last_column_plate_6),
        (first_column_plate_7, last_column_plate_7),
        (first_column_plate_8, last_column_plate_8),
    ]

    for plate_number, (first, last) in enumerate(plate_columns, start=1):
        if (first == 0) != (last == 0):
            raise ValueError(
                f'Plate {plate_number}: first column is {first} and last column is {last}. '
                'Set BOTH to 0 to skip the plate, or set both to a column between 1 and 12.')
        if first != 0 and last < first:
            raise ValueError(
                f'Plate {plate_number}: last column ({last}) cannot be less than first column '
                f'({first}). Fix the parameters and try again.')

    if 0 < grinding_volume < 10:
        raise ValueError(
            f'Tris buffer volume is {grinding_volume}uL. Set it to 0 to skip the Tris buffer step, '
            'or to a volume between 10 and 150uL.')

    plates_used = [first != 0 for first, _ in plate_columns]

    if not plates_used[0]:
        raise ValueError(
            'Plate 1 has no samples. At least one plate is required, and the plates must be '
            'filled starting with plate 1.')

    for plate_number in range(2, 9):
        if plates_used[plate_number - 1] and not plates_used[plate_number - 2]:
            raise ValueError(
                f'Plate {plate_number} has samples but plate {plate_number - 1} does not. The '
                'plates must be used consecutively starting with plate 1, with no gaps.')

    # Defining the total number of columns with samples in each plates
    if first_column_plate_1 == 0 : number_of_columns_plate_1 = 0
    else: number_of_columns_plate_1 = (last_column_plate_1-first_column_plate_1 + 1)
    if first_column_plate_2 == 0 : number_of_columns_plate_2 = 0
    else: number_of_columns_plate_2 = (last_column_plate_2-first_column_plate_2 + 1)
    if first_column_plate_3 == 0 : number_of_columns_plate_3 = 0
    else: number_of_columns_plate_3 = (last_column_plate_3-first_column_plate_3 + 1)
    if first_column_plate_4 == 0 : number_of_columns_plate_4 = 0
    else: number_of_columns_plate_4 = (last_column_plate_4-first_column_plate_4 + 1)
    if first_column_plate_5 == 0 : number_of_columns_plate_5 = 0
    else: number_of_columns_plate_5 = (last_column_plate_5-first_column_plate_5 + 1)
    if first_column_plate_6 == 0 : number_of_columns_plate_6 = 0
    else: number_of_columns_plate_6 = (last_column_plate_6-first_column_plate_6 + 1)
    if first_column_plate_7 == 0 : number_of_columns_plate_7 = 0
    else: number_of_columns_plate_7 = (last_column_plate_7-first_column_plate_7 + 1)
    if first_column_plate_8 == 0 : number_of_columns_plate_8 = 0
    else: number_of_columns_plate_8 = (last_column_plate_8-first_column_plate_8 + 1)
    total_number_of_columns = (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3 + number_of_columns_plate_4
                               + number_of_columns_plate_5 + number_of_columns_plate_6 + number_of_columns_plate_7 + number_of_columns_plate_8)

    # Number of plates to extract (the validation above guarantees they are consecutive)
    number_of_plates_to_extract = sum(plates_used)


# Defining the functions executed in the protocols
    def distribute_from_reservoir(destinations, volume, dispense_height, aspiration_rate, delay_after_aspiration = 0):
        """Multi-dispense one liquid from the reservoir to many columns with the tip already attached.

        Each aspiration serves as many columns as fit in the tip while keeping a 20uL reserve (for
        a clean last dispense) and room for the 10uL air gap. The first dispense of a batch is the
        bare volume; the next ones are the volume plus the 10uL air gap taken after the previous
        dispense. What is left in the tip is blown out back in the reservoir.
        Picking up and dropping the tip is left to the caller.
        """
        reserve = 20
        air_gap = 10
        columns_per_aspiration = max(1, (300 - air_gap - reserve) // volume)

        for start in range(0, len(destinations), columns_per_aspiration):
            batch = destinations[start:start + columns_per_aspiration]

            p300.default_speed = 400
            p300.aspirate(len(batch) * volume + reserve, reservoir_01.bottom(z = reservoir_aspiration_height), rate = aspiration_rate)
            if delay_after_aspiration > 0:
                ctx.delay(seconds = delay_after_aspiration)

            for index, column in enumerate(batch):
                if index == 0:
                    volume_to_dispense = volume
                    p300.default_speed = 400
                else:
                    volume_to_dispense = volume + air_gap
                    p300.default_speed = 100

                p300.dispense(volume_to_dispense, location = column.bottom(z = dispense_height), rate = 1)
                p300.touch_tip(location = column, v_offset = 0.1, radius = 0.4, speed = 50)
                p300.air_gap(air_gap)

            p300.default_speed = 400
            p300.blow_out(location = reservoir_01)

    def Tris_dispense():
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        p300.default_speed = 400
        distribute_from_reservoir(all_samples, volume = grinding_volume, dispense_height = 40,
                                  aspiration_rate = 1)
        p300.drop_tip()

    def ExtractionBuffer_dispense():
        # Single dispense of 295uL of CTAB buffer + 5uL air gap per column
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        p300.default_speed = 400
        for plate in plates:
            for d in plate:
                p300.aspirate(ctab_volume, reservoir_01.bottom(z = reservoir_aspiration_height), rate = 0.85)
                ctx.delay(seconds = 1.5)
                p300.air_gap(5)
                p300.dispense(ctab_volume + 5, d.top(2), rate = 2)
                p300.aspirate(20, d.top(2))                      # Catching the hanging drop...
                p300.dispense(20, reservoir_01.top(z = 0))       # ...and returning it to the reservoir
        p300.blow_out(location = reservoir_01)
        p300.drop_tip()

    def SDS_dispense():
        # 10% SDS is viscous and foams: slower aspiration and a short wait before leaving the liquid
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        p300.default_speed = 400
        distribute_from_reservoir(all_samples, volume = sds_volume, dispense_height = 40,
                                  aspiration_rate = 0.5, delay_after_aspiration = 1.5)
        p300.drop_tip()

    def Supernatant_transfer(samples_plate, final_plate, transfer_tiprack):

        sidewall = types.Point(x = SUPERNATANT_X_OFFSET, y = 0, z = 0)

        for source, destination, t in zip(samples_plate, final_plate, transfer_tiprack):

            p300.pick_up_tip(location = t)
            p300.move_to(source.top(-16).move(sidewall), speed = 400)
            # Going down slowly through the SDS/CTAB semi-solid layer, toward the sidewall, to the aspiration height
            p300.move_to(source.bottom(z = supernatant_aspiration_height).move(sidewall), speed = 15)
            p300.aspirate(supernatant_volume, source.bottom(z = supernatant_aspiration_height).move(sidewall), rate = 0.2)
            p300.air_gap(10)

            p300.default_speed = 200
            p300.dispense(supernatant_volume + 10, destination.top(z = 1), rate = 1)
            p300.blow_out(location = destination.top(z = -1))
            p300.touch_tip(location = destination, v_offset = -3.0, radius = 0.9, speed = 30)

            p300.default_speed = 400
            p300.drop_tip(location = t, home_after = False)                            # Returns the tip to its slot in the transfer tip rack (empty the tip racks at the end of the run)

    time_supernatant_transfer = 30                       # Defining a time (s) variable to calculate the duration of the step

    def isopropanol_dispensing():
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        p300.default_speed = 400

        for plate in final_plates:
            for d in plate:
                p300.aspirate(isopropanol_volume, reservoir_01.bottom(z = reservoir_aspiration_height))
                p300.air_gap(5)
                p300.dispense(isopropanol_volume + 5, d.top(10))
                p300.blow_out(d.top(z = 2))
                #p300.aspirate(10, d.top(10))
                #p300.dispense(volume = 10, location = reservoir_01.top(z = 4))
        p300.drop_tip()

    def ethanol_dispensing():
        p300.default_speed = 400
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        for plate in final_plates:
            for f in plate:
                center_location = f.center()
                p300.aspirate(295, reservoir_01.bottom(z = reservoir_aspiration_height), rate = 1.5)
                p300.air_gap(5)
                p300.dispense(300, center_location.move(types.Point(x = 1.25, y = 0, z = 22)), rate = 0.8) # Dispensing on the sidewall to avoid detachment of the DNA pellet at the bottom of the tubes.
                p300.blow_out(f.top(z = 4))
        p300.drop_tip()

    def EB_dispense():
        p300.default_speed = 400
        p300.pick_up_tip()                          # Next tip of tiprack_9 (A1, A2, ... in order)
        distribute_from_reservoir(all_final_plates, volume = elution_buffer_volume, dispense_height = 16,
                                  aspiration_rate = 0.5)
        p300.drop_tip()

    def truncate(n, decimals=0):                # This function is used to round decimal number for time calculation
        multiplier = 10**decimals
        return int(n * multiplier) / multiplier

#################################################################################################
#
#           REAGENTS                            REAGENTS                        REAGENTS
#
#################################################################################################
    dead_volume_samples_number = 30
    samples_number = total_number_of_columns * 8
    samples_with_dead_volume = samples_number + dead_volume_samples_number

    # CTAB working buffer: exactly ctab_volume (295uL) per sample, for the samples + the 30 extra ones.
    # The composition of the original RoboCTAB recipe is kept. One recipe unit makes 0.5626 mL of working
    # buffer: Stock Lysis Solution A 0.2344 mL + Stock Lysis Solution B 0.2344 mL + Sarkosyl 0.0938 mL,
    # with Metabisulfite 0.0028 g, PVP-K-29 0.0056 g and Rnase 0.2812 uL.
    CTAB_working_buffer_ml = samples_with_dead_volume * ctab_volume / 1000
    CTAB_RECIPE_UNIT_ML = 0.2344 + 0.2344 + 0.0938
    CTAB_SCALE = CTAB_working_buffer_ml / CTAB_RECIPE_UNIT_ML   # Number of recipe units to prepare

    Metabisulfite = round(CTAB_SCALE * 0.0028, 3) # gram
    PVPK29 = round(CTAB_SCALE * 0.0056, 3) # gram
    StockLysisSolution_A = round(CTAB_SCALE * 0.2344, 1) # mL
    StockLysisSolution_B = round(CTAB_SCALE * 0.2344, 1) # mL
    Sarkosyl  = round(CTAB_SCALE * 0.0938, 1) # mL
    Rnase= int(round(CTAB_SCALE * 0.2812, 0))  # uL

    # Ethanol 70% calculator from 95% ethanol
    quantity_needed = int(round((samples_with_dead_volume + 20) * 0.3, 0))# in mL
    C1 = 0.95  # C1 x V1 = C2 x V2
    C2 = 0.7
    V2 = quantity_needed
    V1 = int(round(C2 * V2 / C1, 1))
    volume_of_water1 = V2 - V1 # mL
    volume_of_ethanol95 = V1 # mL

    def reservoir_dead_volume_ml():
        # Volume (mL) sitting in the reservoir below the aspiration height, plus a 3 mm margin
        if reservoir_01.length and reservoir_01.width:
            return reservoir_01.length * reservoir_01.width * (reservoir_aspiration_height + 3) / 1000
        return 40.0

#################################################################################################
#
#              COMMENTS                        COMMENTS                    COMMENTS
#
################################################################################################

    def comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase):
        return f'Set incubator at 65°C. Prepare fresh working buffer : Stock Lysis Solution A {StockLysisSolution_A}ML + Stock Lysis Solution B {StockLysisSolution_B}ML + Sarkosyl {Sarkosyl}ML + Metabisulfite {Metabisulfite}g + PVP-K-29 {PVPK29}g. Add {Rnase}uL of Rnase right before use'

    def comment_reagents_2():
        dead_volume = reservoir_dead_volume_ml()
        SDS = round(samples_with_dead_volume * sds_volume / 1000 + dead_volume, 1)
        Isopropanol = round(samples_with_dead_volume * isopropanol_volume / 1000 + dead_volume, 1)
        return f'10% SDS: prepare {SDS}ML (keep at room temperature) // Isopropanol: {Isopropanol}ML (store at -20°C) // Ethanol 70% prep.: DD Water {volume_of_water1}ML + Ethanol 95% {volume_of_ethanol95}ML (Store at -20°C)'

    comment_beginning = "Centrifuge the samples plates (6000rpm, 10s) then remove sealing tape and add metalic beads."

    def sites_text(numbers):
        # [1, 2, 3] -> '1, 2 & 3'
        numbers = [str(n) for n in numbers]
        if len(numbers) == 1:
            return numbers[0]
        return ', '.join(numbers[:-1]) + ' & ' + numbers[-1]

    def tiprack_9_columns_needed():
        # One tiprack_9 tip column per reagent step that runs (the Tris buffer only when its volume is above 0)
        steps_with_a_tip = [start_step <= 1 and grinding_volume > 0,     # Tris buffer
                            start_step <= 2,                             # CTAB Extraction buffer
                            start_step <= 3,                             # 10% SDS
                            start_step <= 5,                             # Isopropanol
                            start_step <= 6,                             # Ethanol 70%
                            True]                                        # Elution buffer
        return sum(steps_with_a_tip)

    def tiprack_9_text():
        columns = tiprack_9_columns_needed()
        if columns == 1:
            return 'Tip rack on site 11 (tips taken from column 1: column 1 must be full)'
        if columns == 2:
            return 'Tip rack on site 11 (tips taken in order from column 1: columns 1 & 2 must be full)'
        return f'Tip rack on site 11 (tips taken in order from column 1: columns 1 to {columns} must be full)'

    def plates_on_sites(kind, number_of_plates):
        # 'final plate 1 on site 1' or 'final plates 1, 2 & 3 on sites 1, 2 & 3 (final plate 1 on site 1, ...)'
        if number_of_plates == 1:
            return f'{kind} plate 1 on site 1'
        numbers = sites_text(range(1, number_of_plates + 1))
        return f'{kind} plates {numbers} on sites {numbers} ({kind} plate 1 on site 1, plate 2 on site 2, ...)'

    def comment_1(samples_sites):
        comment = f'Place samples plate(s) on site(s) {samples_sites} (samples plate 1 on site 1, plate 2 on site 2, ...) ---- {tiprack_9_text()}'
        if grinding_volume > 0:
            comment += ' ---- Tris buffer reservoir on site 9'
        return comment

    def comment_2(samples_sites):
        return f'START Tris buffer dispensing to samples on sites {samples_sites}'

    def tris_step(samples_sites):
        # Deck setup, then the Tris buffer dispensing. A Tris buffer volume of 0 skips the dispensing.
        ctx.pause(comment_1(samples_sites))
        if grinding_volume > 0:
            ctx.pause(comment_2(samples_sites))
            Tris_dispense()

    comment_spinDown ="After grinding, centrifuge the plates for 30s then remove sealing tape."

    def comment_CTAB_reservoir(samples_sites, number_of_plates):
        if start_step == 2:
            return (f'Starting at step 2 (CTAB Extraction buffer). Place the ground samples plate(s), sealing tape removed: '
                    f'{plates_on_sites("samples", number_of_plates)} ---- {tiprack_9_text()} ---- '
                    'Add Rnase to the CTAB Extraction buffer and place it in the reservoir on site 9')
        if grinding_volume > 0:
            return f'Place samples plate(s) back on site(s) {samples_sites}. Remove the Tris buffer reservoir, add Rnase to the CTAB Extraction buffer and place it in the reservoir on site 9'
        return f'Place samples plate(s) back on site(s) {samples_sites}. Add Rnase to the CTAB Extraction buffer and place it in the reservoir on site 9'

    comment_incubation = 'Seal plates with sealing tape and invert plates 10 times. Spin plates then remove sealing tape and incubate the plates (65C, 60 min)'

    def comment_SDS_reservoir(samples_sites, number_of_plates):
        if start_step == 3:
            return (f'Starting at step 3 (10% SDS). Place the incubated samples plate(s), sealing tape removed: '
                    f'{plates_on_sites("samples", number_of_plates)} ---- {tiprack_9_text()} ---- '
                    'Place the 10% SDS reservoir on site 9')
        return f'After incubation, place the plate(s) back on site(s) {samples_sites}. Remove the CTAB buffer reservoir on site 9 and place the 10% SDS reservoir on site 9'

    comment_start_SDS = 'START 10% SDS dispensing to samples'

    comment_vortex = 'Seal the plate(s) with sealing tape and vortex the plate(s).'

    comment_SDS_centrifugation = 'Centrifuge at 6000 rpm for 15 min at room temperature (Note: Tissue debris will pellet at the bottom of the tube and SDS/CTAB will form a semi-solid layer at the surface)'

    def comment_transfer_setup(batch, previous_batch = None):
        # "batch" holds the plate numbers of one supernatant transfer batch (up to 3 plates): their
        # samples plates go on sites 1, 2, 3, their final plates on sites 4, 5, 6 and their transfer
        # tip racks on sites 7, 8, 9 (pairs 1-4-7, 2-5-8 and 3-6-9).
        count = len(batch)
        plates = sites_text(batch)
        if previous_batch is None and start_step == 4:
            remove = ('Starting at step 4 (Supernatant transfer). Remove the sealing tape from the centrifuged samples plates '
                      '(do not shake them: the pellet and the surface layer must stay in place)')
        elif previous_batch is None:
            remove = 'When centrifugation is done, remove the sealing tape. Remove the 10% SDS reservoir from site 9'
        else:
            previous = sites_text(previous_batch)
            remove = (f'Remove everything on sites 1 to 9: samples plate(s) {previous} (done), '
                      f'final plate(s) {previous} (keep them for the isopropanol step) and transfer tip rack(s) {previous} (set aside)')
        comment = (f'{remove}. Place samples plate(s) {plates} on site(s) {sites_text(range(1, count + 1))}, '
                   f'NEW empty final plate(s) {plates} (96-Deep well, label them with their plate number) on site(s) {sites_text(range(4, count + 4))} '
                   f'and transfer tip rack(s) {plates} on site(s) {sites_text(range(7, count + 7))}')
        if count > 1:
            comment += f' (samples plate {batch[0]}, final plate {batch[0]} and tip rack {batch[0]} on sites 1, 4 and 7, and so on)'
        if previous_batch is None and start_step == 4:
            comment += f' ---- {tiprack_9_text()}'
        return comment

    def comment_start_Supernatant_transfer(batch, time_estimation):
        return f'START supernatant transfer of plate(s) {sites_text(batch)} (~{time_estimation} minutes)'

    def comment_final_setup(last_batch, number_of_plates):
        last = sites_text(last_batch)
        all_plates = sites_text(range(1, number_of_plates + 1))
        comment = f'Remove samples plate(s) {last} and transfer tip rack(s) {last} from the deck. '
        if number_of_plates == 1:
            comment += 'Place final plate 1 on site 1'
        else:
            comment += f'Place every final plate on the site of its number: final plates {all_plates} on sites {all_plates}'
        return comment + '. Place the cold Isopropanol reservoir on site 9'

    def comment_start_final_plates(step, number_of_plates):
        # First deck setup of a run started at step 5, 6 or 7: only the final plates are used
        if step == 5:
            return (f'Starting at step 5 (Isopropanol). Place the final plate(s) holding the transferred supernatant: '
                    f'{plates_on_sites("final", number_of_plates)} ---- {tiprack_9_text()} ---- Place the cold Isopropanol reservoir on site 9')
        if step == 6:
            return (f'Starting at step 6 (Ethanol 70%). Place the final plate(s), isopropanol poured off: '
                    f'{plates_on_sites("final", number_of_plates)} ---- {tiprack_9_text()} ---- Place the Ethanol 70 percent reservoir on site 9')
        return (f'Starting at step 7 (Elution buffer). Place the final plate(s), ethanol evaporated: '
                f'{plates_on_sites("final", number_of_plates)} ---- {tiprack_9_text()} ---- Place the Elution buffer reservoir on site 9')

    def comment_isopropanol_storage(final_sites):
        return f'Seal the plates on sites {final_sites} and invert 20x, then store them at -20C for 20 minutes (or longer: the plates can stay at -20C and the DNA extraction be completed later)'

##############################
# ONE plate 96-well protocol #
##############################
    if number_of_plates_to_extract == 1 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            plates = [samples_P1]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plates = [final_plate_01]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1'
        final_sites = '1'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 1))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on site 1''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 1))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([1], 1))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 1))
            ctx.pause('''START Isopropanol dispensing to plate on site 1''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plate on site 1 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plate to pour off the supernatant then centrifuge the plate (6000rpm, 10sec)''')
            ctx.pause('''Place the plate back on site 1''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 1))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plate on site 1''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plate for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plate to pour off the supernatant then centrifuge the plate (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip rack 1 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 1))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place the plate back on site 1''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plate at 4000rpm 5s. Seal plate with tape and store plate at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

###############################
# TWO plates 96-well protocol #
###############################
    elif number_of_plates_to_extract == 2 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            plates = [samples_P1, samples_P2]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plates = [final_plate_01, final_plate_02]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1 & 2'
        final_sites = '1 & 2'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 2))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1 & 2''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 2))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1 & 2 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([1, 2], 2))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 2))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1 & 2''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1 & 2 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1 & 2''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 2))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1 & 2''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1 & 2 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 2))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1 & 2''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

#################################
# THREE plates 96-well protocol #
#################################
    elif number_of_plates_to_extract == 3 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            plates = [samples_P1, samples_P2, samples_P3]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plates = [final_plate_01, final_plate_02, final_plate_03]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2 & 3'
        final_sites = '1, 2 & 3'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 3))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2 & 3''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 3))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([1, 2, 3], 3))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 3))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2 & 3''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2 & 3 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2 & 3''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 3))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2 & 3''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2 & 3 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 3))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2 & 3''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

################################
# FOUR plates 96-well protocol #
################################
    elif number_of_plates_to_extract == 4 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, '4', label = 'Samples plate 4')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 4')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 4')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            plates = [samples_P1, samples_P2, samples_P3, samples_P4]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3 & 4'
        final_sites = '1, 2, 3 & 4'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 4))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2, 3 & 4''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 4))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Batch 2: plate(s) 4 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([4], previous_batch = [1, 2, 3]))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_4, new_location = 1)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = 7)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_4) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([4], time_estimation))

            Supernatant_transfer(samples_P4, final_plate_04, transfer_tiprack_04)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([4], 4))
            ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 4))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2, 3 & 4''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2, 3 & 4 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2, 3 & 4''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 4))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2, 3 & 4''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2, 3 & 4 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 4))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2, 3 & 4''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

################################
# FIVE plates 96-well protocol #
################################
    elif number_of_plates_to_extract == 5 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, '4', label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, '5', label = 'Samples plate 5')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 5')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 5')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            samples_P5 = samples_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            plates = [samples_P1, samples_P2, samples_P3, samples_P4, samples_P5]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            transfer_tiprack_05 = transfer_tiprack_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plate_05 = final_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04, final_plate_05]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3, 4 & 5'
        final_sites = '1, 2, 3, 4 & 5'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 5))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2, 3, 4 & 5''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 5))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Batch 2: plate(s) 4 & 5 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([4, 5], previous_batch = [1, 2, 3]))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_4, new_location = 1)
            ctx.move_labware(labware = samples_plate_5, new_location = 2)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = 7)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = 8)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_4 + number_of_columns_plate_5) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([4, 5], time_estimation))

            Supernatant_transfer(samples_P4, final_plate_04, transfer_tiprack_04)
            Supernatant_transfer(samples_P5, final_plate_05, transfer_tiprack_05)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([4, 5], 5))
            ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 5))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2, 3, 4 & 5''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2, 3, 4 & 5 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2, 3, 4 & 5''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 5))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2, 3, 4 & 5''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2, 3, 4 & 5 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 5))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2, 3, 4 & 5''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

###############################
# SIX plates 96-well protocol #
###############################
    elif number_of_plates_to_extract == 6 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, '4', label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, '5', label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, '6', label = 'Samples plate 6')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 6')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 6')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            samples_P5 = samples_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            samples_P6 = samples_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
            plates = [samples_P1, samples_P2, samples_P3, samples_P4, samples_P5, samples_P6]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            transfer_tiprack_05 = transfer_tiprack_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            transfer_tiprack_06 = transfer_tiprack_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plate_05 = final_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
        final_plate_06 = final_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04, final_plate_05, final_plate_06]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3, 4, 5 & 6'
        final_sites = '1, 2, 3, 4, 5 & 6'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 6))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2, 3, 4, 5 & 6''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 6))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Batch 2: plate(s) 4, 5 & 6 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([4, 5, 6], previous_batch = [1, 2, 3]))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_4, new_location = 1)
            ctx.move_labware(labware = samples_plate_5, new_location = 2)
            ctx.move_labware(labware = samples_plate_6, new_location = 3)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = final_plate_6, new_location = 6)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = 7)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = 8)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_4 + number_of_columns_plate_5 + number_of_columns_plate_6) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([4, 5, 6], time_estimation))

            Supernatant_transfer(samples_P4, final_plate_04, transfer_tiprack_04)
            Supernatant_transfer(samples_P5, final_plate_05, transfer_tiprack_05)
            Supernatant_transfer(samples_P6, final_plate_06, transfer_tiprack_06)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([4, 5, 6], 6))
            ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 6))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2, 3, 4, 5 & 6''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2, 3, 4, 5 & 6 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2, 3, 4, 5 & 6''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 6))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2, 3, 4, 5 & 6''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2, 3, 4, 5 & 6 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 6))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2, 3, 4, 5 & 6''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

#################################
# SEVEN plates 96-well protocol #
#################################
    elif number_of_plates_to_extract == 7 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, '4', label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, '5', label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, '6', label = 'Samples plate 6')
            samples_plate_7 = ctx.load_labware(samples_plate_type, '7', label = 'Samples plate 7')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 7')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
            transfer_tiprack_7 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 7')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 6')
            samples_plate_7 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 7')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 7')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
            transfer_tiprack_7 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 7')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, '7', label = 'Final plate 7')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            samples_P5 = samples_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            samples_P6 = samples_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
            samples_P7 = samples_plate_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]
            plates = [samples_P1, samples_P2, samples_P3, samples_P4, samples_P5, samples_P6, samples_P7]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            transfer_tiprack_05 = transfer_tiprack_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            transfer_tiprack_06 = transfer_tiprack_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
            transfer_tiprack_07 = transfer_tiprack_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plate_05 = final_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
        final_plate_06 = final_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
        final_plate_07 = final_plate_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04, final_plate_05, final_plate_06, final_plate_07]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3, 4, 5, 6 & 7'
        final_sites = '1, 2, 3, 4, 5, 6 & 7'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 7))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2, 3, 4, 5, 6 & 7''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 7))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_7, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Batch 2: plate(s) 4, 5 & 6 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([4, 5, 6], previous_batch = [1, 2, 3]))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_4, new_location = 1)
            ctx.move_labware(labware = samples_plate_5, new_location = 2)
            ctx.move_labware(labware = samples_plate_6, new_location = 3)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = final_plate_6, new_location = 6)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = 7)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = 8)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_4 + number_of_columns_plate_5 + number_of_columns_plate_6) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([4, 5, 6], time_estimation))

            Supernatant_transfer(samples_P4, final_plate_04, transfer_tiprack_04)
            Supernatant_transfer(samples_P5, final_plate_05, transfer_tiprack_05)
            Supernatant_transfer(samples_P6, final_plate_06, transfer_tiprack_06)

            # Batch 3: plate(s) 7 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([7], previous_batch = [4, 5, 6]))
            ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_7, new_location = 1)
            ctx.move_labware(labware = final_plate_7, new_location = 4)
            ctx.move_labware(labware = transfer_tiprack_7, new_location = 7)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_7) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([7], time_estimation))

            Supernatant_transfer(samples_P7, final_plate_07, transfer_tiprack_07)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([7], 7))
            ctx.move_labware(labware = samples_plate_7, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_7, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_7, new_location = 7)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = final_plate_6, new_location = 6)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 7))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2, 3, 4, 5, 6 & 7''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2, 3, 4, 5, 6 & 7 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2, 3, 4, 5, 6 & 7''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 7))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2, 3, 4, 5, 6 & 7''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2, 3, 4, 5, 6 & 7 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 7))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2, 3, 4, 5, 6 & 7''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

#################################
# EIGHT plates 96-well protocol #
#################################
    elif number_of_plates_to_extract == 8 :

        # Load Labware -- where everything starts depends on the "Start at step" parameter:
        #   steps 1-3: samples plate k on site k and the reservoir on site 9 (final plates and transfer tip racks off deck)
        #   step 4:    transfer batch 1 on the deck (samples plates on sites 1-3, final plates on 4-6, transfer tip racks on 7-9)
        #   steps 5-7: final plate k on site k and the reservoir on site 9 (samples plates and transfer tip racks not used)
        # tiprack_9 is always on site 11.
        tiprack_9 = ctx.load_labware(tipsbox, '11', label = 'Tip rack (reagents)')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        if start_step <= 3:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, '4', label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, '5', label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, '6', label = 'Samples plate 6')
            samples_plate_7 = ctx.load_labware(samples_plate_type, '7', label = 'Samples plate 7')
            samples_plate_8 = ctx.load_labware(samples_plate_type, '8', label = 'Samples plate 8')
            # Placed on the deck for the supernatant transfer (final plates on sites 4-6, transfer tip racks on sites 7-9)
            final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 7')
            final_plate_8 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 8')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
            transfer_tiprack_7 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 7')
            transfer_tiprack_8 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 8')
        elif start_step == 4:
            # The reservoir comes back on site 9 for the isopropanol step
            reservoir_1 = ctx.load_labware(reservoir_type, protocol_api.OFF_DECK, label = 'Reservoir')
            samples_plate_1 = ctx.load_labware(samples_plate_type, '1', label = 'Samples plate 1')
            samples_plate_2 = ctx.load_labware(samples_plate_type, '2', label = 'Samples plate 2')
            samples_plate_3 = ctx.load_labware(samples_plate_type, '3', label = 'Samples plate 3')
            samples_plate_4 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 4')
            samples_plate_5 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 5')
            samples_plate_6 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 6')
            samples_plate_7 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 7')
            samples_plate_8 = ctx.load_labware(samples_plate_type, protocol_api.OFF_DECK, label = 'Samples plate 8')
            final_plate_1 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 7')
            final_plate_8 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK, label = 'Final plate 8')
            transfer_tiprack_1 = ctx.load_labware(tipsbox, '7', label = 'Transfer tip rack 1')
            transfer_tiprack_2 = ctx.load_labware(tipsbox, '8', label = 'Transfer tip rack 2')
            transfer_tiprack_3 = ctx.load_labware(tipsbox, '9', label = 'Transfer tip rack 3')
            transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 4')
            transfer_tiprack_5 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 5')
            transfer_tiprack_6 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 6')
            transfer_tiprack_7 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 7')
            transfer_tiprack_8 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK, label = 'Transfer tip rack 8')
        else:
            reservoir_1 = ctx.load_labware(reservoir_type, '9', label = 'Reservoir')
            final_plate_1 = ctx.load_labware(final_plate_type, '1', label = 'Final plate 1')
            final_plate_2 = ctx.load_labware(final_plate_type, '2', label = 'Final plate 2')
            final_plate_3 = ctx.load_labware(final_plate_type, '3', label = 'Final plate 3')
            final_plate_4 = ctx.load_labware(final_plate_type, '4', label = 'Final plate 4')
            final_plate_5 = ctx.load_labware(final_plate_type, '5', label = 'Final plate 5')
            final_plate_6 = ctx.load_labware(final_plate_type, '6', label = 'Final plate 6')
            final_plate_7 = ctx.load_labware(final_plate_type, '7', label = 'Final plate 7')
            final_plate_8 = ctx.load_labware(final_plate_type, '8', label = 'Final plate 8')

        # Load Instrument (tiprack_9 tips are taken in order; every transfer tip is picked up by its location in its transfer tip rack)
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        if start_step <= 4:
            samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            samples_P5 = samples_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            samples_P6 = samples_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
            samples_P7 = samples_plate_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]
            samples_P8 = samples_plate_8.rows()[0][first_column_plate_8 - 1 : last_column_plate_8]
            plates = [samples_P1, samples_P2, samples_P3, samples_P4, samples_P5, samples_P6, samples_P7, samples_P8]
            all_samples = [well for plate in plates for well in plate]

            transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
            transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
            transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
            transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
            transfer_tiprack_05 = transfer_tiprack_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
            transfer_tiprack_06 = transfer_tiprack_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
            transfer_tiprack_07 = transfer_tiprack_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]
            transfer_tiprack_08 = transfer_tiprack_8.rows()[0][first_column_plate_8 - 1 : last_column_plate_8]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plate_05 = final_plate_5.rows()[0][first_column_plate_5 - 1 : last_column_plate_5]
        final_plate_06 = final_plate_6.rows()[0][first_column_plate_6 - 1 : last_column_plate_6]
        final_plate_07 = final_plate_7.rows()[0][first_column_plate_7 - 1 : last_column_plate_7]
        final_plate_08 = final_plate_8.rows()[0][first_column_plate_8 - 1 : last_column_plate_8]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04, final_plate_05, final_plate_06, final_plate_07, final_plate_08]
        all_final_plates = [well for plate in final_plates for well in plate]

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3, 4, 5, 6, 7 & 8'
        final_sites = '1, 2, 3, 4, 5, 6, 7 & 8'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')

        # ---- Step 1: Tris grinding buffer, grinding and spin down ----
        if start_step <= 1:
            ctx.pause(comment_beginning)
            tris_step(samples_sites)

            ctx.pause('''Centrifugate the plates (6000rpm, 5s), seal plates and grind samples on a tyssus-lyser machine''')
            ctx.pause(comment_spinDown)

        # ---- Step 2: CTAB Extraction buffer and incubation ----
        if start_step <= 2:
            ctx.pause(comment_CTAB_reservoir(samples_sites, 8))
            ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2, 3, 4, 5, 6, 7 & 8''')

            ExtractionBuffer_dispense()

            ctx.pause(comment_incubation)

        # ---- Step 3: 10% SDS, vortex and centrifugation ----
        if start_step <= 3:
            ctx.pause(comment_SDS_reservoir(samples_sites, 8))
            ctx.pause(comment_start_SDS)

            SDS_dispense()

            ctx.pause(comment_vortex)
            ctx.pause(comment_SDS_centrifugation)

        # ---- Step 4: Supernatant transfer ----
        if start_step <= 4:
            # Batch 1: plate(s) 1, 2 & 3 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([1, 2, 3]))
            if start_step < 4:                                  # Starting at step 4, batch 1 is already loaded in place
                ctx.move_labware(labware = reservoir_1, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_7, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = samples_plate_8, new_location = protocol_api.OFF_DECK)
                ctx.move_labware(labware = final_plate_1, new_location = 4)
                ctx.move_labware(labware = final_plate_2, new_location = 5)
                ctx.move_labware(labware = final_plate_3, new_location = 6)
                ctx.move_labware(labware = transfer_tiprack_1, new_location = 7)
                ctx.move_labware(labware = transfer_tiprack_2, new_location = 8)
                ctx.move_labware(labware = transfer_tiprack_3, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([1, 2, 3], time_estimation))

            Supernatant_transfer(samples_P1, final_plate_01, transfer_tiprack_01)
            Supernatant_transfer(samples_P2, final_plate_02, transfer_tiprack_02)
            Supernatant_transfer(samples_P3, final_plate_03, transfer_tiprack_03)

            # Batch 2: plate(s) 4, 5 & 6 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([4, 5, 6], previous_batch = [1, 2, 3]))
            ctx.move_labware(labware = samples_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_1, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_2, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_3, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_4, new_location = 1)
            ctx.move_labware(labware = samples_plate_5, new_location = 2)
            ctx.move_labware(labware = samples_plate_6, new_location = 3)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = final_plate_6, new_location = 6)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = 7)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = 8)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = 9)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_4 + number_of_columns_plate_5 + number_of_columns_plate_6) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([4, 5, 6], time_estimation))

            Supernatant_transfer(samples_P4, final_plate_04, transfer_tiprack_04)
            Supernatant_transfer(samples_P5, final_plate_05, transfer_tiprack_05)
            Supernatant_transfer(samples_P6, final_plate_06, transfer_tiprack_06)

            # Batch 3: plate(s) 7 & 8 (samples on sites 1-3, final plates on sites 4-6, transfer tip racks on sites 7-9)
            ctx.pause(comment_transfer_setup([7, 8], previous_batch = [4, 5, 6]))
            ctx.move_labware(labware = samples_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_4, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_5, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_6, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_7, new_location = 1)
            ctx.move_labware(labware = samples_plate_8, new_location = 2)
            ctx.move_labware(labware = final_plate_7, new_location = 4)
            ctx.move_labware(labware = final_plate_8, new_location = 5)
            ctx.move_labware(labware = transfer_tiprack_7, new_location = 7)
            ctx.move_labware(labware = transfer_tiprack_8, new_location = 8)

            time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_7 + number_of_columns_plate_8) / 60, 1))
            ctx.pause(comment_start_Supernatant_transfer([7, 8], time_estimation))

            Supernatant_transfer(samples_P7, final_plate_07, transfer_tiprack_07)
            Supernatant_transfer(samples_P8, final_plate_08, transfer_tiprack_08)

            # Isopropanol, Ethanol and Elution buffer: final plate k on site k, reservoir on site 9
            ctx.pause(comment_final_setup([7, 8], 8))
            ctx.move_labware(labware = samples_plate_7, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = samples_plate_8, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_7, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = transfer_tiprack_8, new_location = protocol_api.OFF_DECK)
            ctx.move_labware(labware = final_plate_7, new_location = 7)
            ctx.move_labware(labware = final_plate_8, new_location = 8)
            ctx.move_labware(labware = final_plate_1, new_location = 1)
            ctx.move_labware(labware = final_plate_2, new_location = 2)
            ctx.move_labware(labware = final_plate_3, new_location = 3)
            ctx.move_labware(labware = final_plate_4, new_location = 4)
            ctx.move_labware(labware = final_plate_5, new_location = 5)
            ctx.move_labware(labware = final_plate_6, new_location = 6)
            ctx.move_labware(labware = reservoir_1, new_location = 9)

        # ---- Step 5: Isopropanol, -20C storage, centrifugation and pour off ----
        if start_step <= 5:
            if start_step == 5:
                ctx.pause(comment_start_final_plates(5, 8))
            ctx.pause('''START Isopropanol dispensing to plates on sites 1, 2, 3, 4, 5, 6, 7 & 8''')

            isopropanol_dispensing()

            ctx.pause(comment_isopropanol_storage(final_sites))
            ctx.pause('''Centrifugate the plates on sites 1, 2, 3, 4, 5, 6, 7 & 8 (10min, 6000 rpm)''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')
            ctx.pause('''Place plates back to respective sites 1, 2, 3, 4, 5, 6, 7 & 8''')

        # ---- Step 6: Ethanol 70%, centrifugation, pour off and evaporation ----
        if start_step <= 6:
            if start_step == 6:
                ctx.pause(comment_start_final_plates(6, 8))
            else:
                ctx.pause('''Remove Isopropanol reservoir on site 9, add Ethanol 70 percent reservoir to site 9''')
            ctx.pause('''START Ethanol dispensing to plates on sites 1, 2, 3, 4, 5, 6, 7 & 8''')

            ethanol_dispensing()

            ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')
            ctx.pause('''Gently invert the plates to pour off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

            if start_step <= 4:                                  # The transfer tip racks were used in this run
                ctx.pause('''Evaporate ethanol (20min, 45C). Empty the transfer tip racks 1, 2, 3, 4, 5, 6, 7 & 8 (place tips in trash)''')
            else:
                ctx.pause('''Evaporate ethanol (20min, 45C)''')

        # ---- Step 7: Elution buffer ----
        if start_step == 7:
            ctx.pause(comment_start_final_plates(7, 8))
        else:
            ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 9 and place Elution buffer on site 9''')
            ctx.pause('''When evaporation is done, place plates back to respective sites 1, 2, 3, 4, 5, 6, 7 & 8''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')
