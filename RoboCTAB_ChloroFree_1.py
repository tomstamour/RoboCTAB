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
# Tip usage: the Tris buffer (optional), CTAB buffer and SDS dispensing all use ONE tip: the tip of
# the transfer tip rack 1 that belongs to the first sample column of plate 1. That tip stays on the
# pipette until it has transferred the supernatant of that same column, then it is put back in its
# slot. Every transfer tip is put back in place so it can be reused to pipette off the isopropanol
# and the ethanol. "tiprack_9" provides the tips for Isopropanol (A1), Ethanol 70% (A2) and Elution
# buffer (A3).
####################################################################################################


# Running the Opentrons API
from opentrons import protocol_api
from opentrons import types

metadata = {
    'protocolName': 'RoboCTAB ChloroFree -- v1.0 --',
    'author': 'Boucher St-Amour et al.',
    'description': (
        'Chloroform-free automated CTAB DNA extraction for 1 to 4 x 96-well plates. '
        'After the CTAB incubation, 30uL of 10% SDS is added to each sample; the plates are sealed, '
        'vortexed and centrifuged (tissue debris pellets at the bottom and SDS/CTAB forms a '
        'semi-solid layer at the surface). The supernatant is then transferred to clean plates by '
        'aspirating below the surface layer, near the sidewall, and the DNA is precipitated with '
        'isopropanol, washed with 70% ethanol and resuspended in elution buffer. A single reservoir '
        'site is used for every liquid.'
    ),
}

requirements = {'robotType': 'OT-2', 'apiLevel': '2.22'}


def add_parameters(parameters):
    """The values the user sets in the Opentrons app before starting the run.

    Opentrons caps these strings: display_name <= 30 characters, description <= 100 characters,
    choice display_name <= 30 characters and unit <= 10 characters.
    """

    # ---- Which columns hold samples, per plate --------------------------------------------------
    # 0 means "this plate is not used". The plates must be filled in order: plate 1 before plate 2,
    # and so on. run() rejects out-of-order and inconsistent combinations before the run starts.
    column_choices = [{'display_name': str(n), 'value': n} for n in range(0, 13)]

    for plate_number, (first_default, last_default) in enumerate(
            [(1, 12), (1, 12), (0, 0), (0, 0)], start=1):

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
        default=3.5,
        minimum=0.5,
        maximum=20.0,
        unit='mm',
    )

    parameters.add_float(
        variable_name='supernatant_aspiration_height',
        display_name='Supernatant aspiration height',
        description='Tip height above the tube bottom for the supernatant: above pellet, under the layer.',
        default=4.0,
        minimum=1.0,
        maximum=20.0,
        unit='mm',
    )

    # ---- Labware -------------------------------------------------------------------------------
    # The custom definitions have to be uploaded to your Opentrons app, otherwise analysis fails.
    plate_choices = [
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
        default='1.2ml_simport_vwr_t1102_96well',
        choices=plate_choices,
    )

    parameters.add_str(
        variable_name='final_plate_type',
        display_name='Final plate',
        description='Plate the supernatant (DNA) is transfered to. Optimized for 1.2ml plates.',
        default='1.2ml_simport_vwr_t1102_96well',
        choices=plate_choices,
    )

    parameters.add_str(
        variable_name='reservoir_type',
        display_name='Reservoir',
        description='Reservoir for every liquid (Tris, CTAB, SDS, IPA, EtOH, EB). Min. capacity 200ml.',
        default='axygen_1_reservoir_300000ul',
        choices=[
            {'display_name': 'Axygen 300 mL', 'value': 'axygen_1_reservoir_300000ul'},
            {'display_name': 'Agilent 290 mL', 'value': 'agilent_1_reservoir_290ml'},
        ],
    )

    # ---- Options -------------------------------------------------------------------------------
    parameters.add_bool(
        variable_name='pipetteOff_isopropanol',
        display_name='Pipette off isopropanol',
        description='On: the robot pipettes the isopropanol off. Off: you pour it off by hand.',
        default=False,
    )

    parameters.add_bool(
        variable_name='pipetteOff_ethanol',
        display_name='Pipette off ethanol',
        description='On: the robot pipettes the ethanol off. Off: you pour it off by hand.',
        default=False,
    )


def run(ctx):

    # Runtime parameters only exist inside run(). Rebinding them to locals keeps every function
    # below (and its closure) readable.
    first_column_plate_1 = ctx.params.first_column_plate_1
    last_column_plate_1 = ctx.params.last_column_plate_1
    first_column_plate_2 = ctx.params.first_column_plate_2
    last_column_plate_2 = ctx.params.last_column_plate_2
    first_column_plate_3 = ctx.params.first_column_plate_3
    last_column_plate_3 = ctx.params.last_column_plate_3
    first_column_plate_4 = ctx.params.first_column_plate_4
    last_column_plate_4 = ctx.params.last_column_plate_4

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

    pipetteOff_isopropanol = ctx.params.pipetteOff_isopropanol
    pipetteOff_ethanol = ctx.params.pipetteOff_ethanol

    # Fixed volumes of the ChloroFree method
    ctab_volume = 295                # CTAB extraction buffer, single dispense + 5uL air gap
    sds_volume = 30                  # 10% SDS added after the CTAB incubation

    # The supernatant is aspirated toward the sidewall, this far (mm) from the center of the tube,
    # to stay away from the pellet sitting at the center of the round bottom.
    SUPERNATANT_X_OFFSET = 2

    # Validating the column selection. The Opentrons app re-analyses the protocol as soon as the
    # parameters change, so a bad combination is reported before the run can be started.
    plate_columns = [
        (first_column_plate_1, last_column_plate_1),
        (first_column_plate_2, last_column_plate_2),
        (first_column_plate_3, last_column_plate_3),
        (first_column_plate_4, last_column_plate_4),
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

    for plate_number in range(2, 5):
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
    total_number_of_columns = number_of_columns_plate_1 + number_of_columns_plate_2 + number_of_columns_plate_3 + number_of_columns_plate_4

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

    def use_shared_tip():
        # The Tris, CTAB and SDS steps share the tip of the first sample column of plate 1 (taken from
        # transfer tip rack 1). It stays on the pipette until it transfers the supernatant of that column.
        if not p300.has_tip:
            p300.pick_up_tip(shared_tip)

    def Tris_dispense():
        use_shared_tip()
        p300.default_speed = 400
        distribute_from_reservoir(all_samples, volume = grinding_volume, dispense_height = 40,
                                  aspiration_rate = 1)

    def ExtractionBuffer_dispense():
        # Single dispense of 295uL of CTAB buffer + 5uL air gap per column
        use_shared_tip()
        p300.default_speed = 400
        for plate in plates:
            for d in plate:
                p300.aspirate(ctab_volume, reservoir_01.bottom(z = reservoir_aspiration_height), rate = 0.85)
                ctx.delay(seconds = 1.5)
                p300.air_gap(5)
                p300.dispense(ctab_volume + 5, d.top(2), rate = 2)
                p300.aspirate(20, d.top(2))                      # Catching the hanging drop...
                p300.dispense(20, reservoir_01.top(z = 0))       # ...and returning it to the reservoir
        # The tip stays on the pipette: it is reused for the SDS step

    def SDS_dispense():
        # 10% SDS is viscous and foams: slower aspiration and a short wait before leaving the liquid
        use_shared_tip()
        p300.default_speed = 400
        distribute_from_reservoir(all_samples, volume = sds_volume, dispense_height = 40,
                                  aspiration_rate = 0.5, delay_after_aspiration = 1.5)
        # The tip stays on the pipette: it is reused to transfer the first sample column of plate 1

    def Supernatant_transfer(samples_plate, final_plate, transfer_tiprack):

        sidewall = types.Point(x = SUPERNATANT_X_OFFSET, y = 0, z = 0)

        for source, destination, t in zip(samples_plate, final_plate, transfer_tiprack):

            # The first sample column of plate 1 is transferred with the shared tip already on the
            # pipette (Tris/CTAB/SDS tip, which comes from this same slot "t")
            if not p300.has_tip:
                p300.pick_up_tip(location = t)
            p300.move_to(source.top(-16).move(sidewall), speed = 400)
            # Going down slowly through the SDS/CTAB semi-solid layer, toward the sidewall, to the aspiration height
            p300.move_to(source.bottom(z = supernatant_aspiration_height).move(sidewall), speed = 15)
            p300.aspirate(supernatant_volume, source.bottom(z = supernatant_aspiration_height).move(sidewall), rate = 0.4)
            p300.air_gap(10)

            p300.default_speed = 200
            p300.dispense(supernatant_volume + 10, destination.top(z = 1), rate = 1)
            p300.blow_out(location = destination.top(z = -1))
            p300.touch_tip(location = destination, v_offset = -3.5, radius = 1.2, speed = 40)

            p300.default_speed = 400
            p300.drop_tip(location = t, home_after = False)                            # This will return the tip in the tip rack at the same location were it was attached, to reuse it for removing isopropanol and ethanol.

    time_supernatant_transfer = 30                       # Defining a time (s) variable to calculate the duration of the step

    def isopropanol_dispensing():
        p300.pick_up_tip(tiprack_9['A1'])
        p300.default_speed = 400

        for plate in final_plates:
            for d in plate:
                p300.aspirate(isopropanol_volume, reservoir_01.bottom(z = reservoir_aspiration_height))
                p300.air_gap(5)
                p300.dispense(isopropanol_volume + 5, d.top(10))
                p300.aspirate(10, d.top(10))
                p300.dispense(volume = 10, location = reservoir_01.top(z = 4))
        p300.drop_tip()

    def isopropanol_discarding(final_plate, transfer_tiprack):
        for s, t in zip(final_plate, transfer_tiprack):
            p300.default_speed = 400
            p300.pick_up_tip(location = t)

            # Doing a blow out on the side walls of the tiprak
            center_location = t.center()
            p300.blow_out(location = t.top(z = -8))
            p300.blow_out(center_location.move(types.Point(x = 1, y = 4, z = 21.5)))
            p300.blow_out(center_location.move(types.Point(x = 1, y =-4, z = 21.5)))
            p300.blow_out(center_location.move(types.Point(x = 4, y = 1, z = 21.5)))
            p300.blow_out(center_location.move(types.Point(x =-4, y = 1, z = 21.5)))
            p300.blow_out(center_location.move(types.Point(x = 0, y = 0, z = 21.5)))

            p300.aspirate(location =s.bottom(z = 8), volume = 295, rate = 0.7)
            p300.air_gap(5)
            p300.dispense(location = trash, volume = p300.current_volume, rate = 2)   # Emptying the tips (since API 2.16 a fixed volume larger than the tip content raises an error).
            p300.move_to(location = s.top(z = 5))   # air_gap() needs a well as its cached location, and since API 2.16 the trash is a TrashBin, not a well. So the air gap is taken above the well instead of above the trash.
            p300.air_gap(5)

            p300.move_to(location = s.bottom(14))
            p300.dispense(location = s.bottom(14), volume = 5)
            p300.move_to(location = s.bottom(z = 4), speed = 30)
            p300.aspirate(location =s.bottom(z = 4), volume = 295, rate = 0.4)
            p300.dispense(location = trash, volume = p300.current_volume, rate = 2)
            p300.move_to(location = s.top(z = 5))   # see the note above: air gap taken above the well, not above the trash
            p300.air_gap(5)

            p300.move_to(location = s.bottom(11))
            p300.dispense(location = s.bottom(11), volume = 5)
            p300.move_to(location = s.bottom(z = 1.75), speed = 30)
            p300.aspirate(location =s.bottom(z = 1.75), volume = 70, rate = 0.1)
            p300.air_gap(5)

            p300.default_speed = 400
            p300.drop_tip(location = t, home_after = False)

    time_isopropanol_discarding = 55

    def ethanol_dispensing():
        p300.default_speed = 400
        p300.pick_up_tip(tiprack_9['A2'])
        for plate in final_plates:
            for f in plate:
                center_location = f.center()
                p300.aspirate(295, reservoir_01.bottom(z = reservoir_aspiration_height), rate = 1.5)
                p300.air_gap(5)
                p300.dispense(300, center_location.move(types.Point(x = 1.25, y = 0, z = 22)), rate = 0.8) # Dispensing on the sidewall to avoid detachment of the DNA pellet at the bottom of the tubes.
                p300.blow_out(f.top(z = 4))
        p300.drop_tip()

    def ethanol_discarding(final_plate, transfer_tiprack):
        for s, t in zip(final_plate, transfer_tiprack):
            p300.pick_up_tip(location = t)
            p300.move_to(location = t.top(z = 0)) # Experimental to avoid the Homing after picking up the tip

            # Doing a blow out on the side walls of the tiprak
            center_location = t.center()
            p300.blow_out(location = t.top(z = -8))
            p300.blow_out(center_location.move(types.Point(x = 1, y = 4, z = 21)))
            p300.blow_out(center_location.move(types.Point(x = 1, y =-4, z = 21)))
            p300.blow_out(center_location.move(types.Point(x = 4, y = 1, z = 21)))
            p300.blow_out(center_location.move(types.Point(x =-4, y = 1, z = 21)))
            p300.blow_out(center_location.move(types.Point(x = 0, y = 0, z = 21)))

            p300.aspirate(location =s.bottom(z = 5), volume = 200, rate = 0.7)

            p300.move_to(location = s.bottom(z = 3), speed = 20)
            p300.aspirate(location =s.bottom(z = 3), volume = 60, rate = 0.2)

            p300.move_to(location = s.bottom(z = 2), speed = 10)
            p300.aspirate(location =s.bottom(z = 2), volume = 35, rate = 0.1)
            p300.air_gap(5)

            p300.drop_tip(t, home_after = False)

    time_ethanol_discarding = 32                       # Defining a time (s) variable to calculate the duration of the step

    def EB_dispense():
        p300.default_speed = 400
        p300.pick_up_tip(tiprack_9['A3'])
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
    dead_volume_samples_number = 20
    samples_number = total_number_of_columns * 8
    samples_with_dead_volume = samples_number + dead_volume_samples_number

    # The working buffer recipe was sized for 400uL of CTAB buffer per sample; only 295uL are used now
    CTAB_SCALE = ctab_volume / 400

    Metabisulfite = round(samples_with_dead_volume * 0.0028 * CTAB_SCALE, 3) # gram/sample
    PVPK29 = round(samples_with_dead_volume * 0.0056 * CTAB_SCALE, 3) # gram/sample
    StockLysisSolution_A = round(samples_with_dead_volume * 0.2344 * CTAB_SCALE, 1) # mL/sample
    StockLysisSolution_B = round(samples_with_dead_volume * 0.2344 * CTAB_SCALE, 1) # mL/sample
    Sarkosyl  = round(samples_with_dead_volume * 0.0938 * CTAB_SCALE, 1) # mL/sample
    Rnase= int(round(samples_with_dead_volume * 0.2812 * CTAB_SCALE, 0))  # uL/sample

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

    def comment_1(samples_sites, tipracks_sites, reservoir_site):
        comment = f'Place samples plate(s) on site(s) {samples_sites} ---- Tip rack(s) on site(s) {tipracks_sites}'
        if grinding_volume > 0:
            comment += f' ---- Tris buffer reservoir on site {reservoir_site}'
        return comment

    def comment_2(samples_sites):
        return f'START Tris buffer dispensing to samples on sites {samples_sites}'

    def tris_step(samples_sites, tipracks_sites, reservoir_site):
        # Deck setup, then the Tris buffer dispensing. A Tris buffer volume of 0 skips the dispensing.
        ctx.pause(comment_1(samples_sites, tipracks_sites, reservoir_site))
        if grinding_volume > 0:
            ctx.pause(comment_2(samples_sites))
            Tris_dispense()

    comment_spinDown ="After grinding, centrifuge the plates for 30s then remove sealing tape."

    def comment_CTAB_reservoir(samples_sites, reservoir_site):
        if grinding_volume > 0:
            return f'Place samples plate(s) back on site(s) {samples_sites}. Remove the Tris buffer reservoir, add Rnase to the CTAB Extraction buffer and place it in the reservoir on site {reservoir_site}'
        return f'Place samples plate(s) back on site(s) {samples_sites}. Add Rnase to the CTAB Extraction buffer and place it in the reservoir on site {reservoir_site}'

    comment_incubation = 'Seal plates with sealing tape and invert plates 10 times. Spin plates then remove sealing tape and incubate the plates (65C, 60 min)'

    def comment_SDS_reservoir(samples_sites, reservoir_site):
        return f'After incubation, place the plate(s) back on site(s) {samples_sites}. Remove the CTAB buffer reservoir on site {reservoir_site} and place the 10% SDS reservoir on site {reservoir_site}'

    comment_start_SDS = 'START 10% SDS dispensing to samples'

    comment_vortex = 'Seal the plate(s) with sealing tape and vortex the plate(s).'

    comment_SDS_centrifugation = 'Centrifuge at 6000 rpm for 15 min at room temperature (Note: Tissue debris will pellet at the bottom of the tube and SDS/CTAB will form a semi-solid layer at the surface)'

    def comment_start_Supernatant_transfer(time_estimation):
        return f'START supernatant transfer (~{time_estimation} minutes)'

    def comment_isopropanol_storage(final_sites):
        return f'Seal the plates on sites {final_sites} and invert 20x, then store them at -20C for 20 minutes (or longer: the plates can stay at -20C and the DNA extraction be completed later)'

    def comment_start_Isopropanol_discarding(time_estimation):
        return f'START Isopropanol discarding (~{time_estimation} minutes)'

    def comment_start_Ethanol_discarding(time_estimation):
        return f'START Ethanol discarding (~{time_estimation} minutes)'

################################            ##
#                              #          ####
# ONE plate (96-well) protocol #            ##
#                              #            ##
################################           ####
    if number_of_plates_to_extract == 1 :

        # Load Labware
        tiprack_9 = ctx.load_labware(tipsbox, '5')
        transfer_tiprack_1 = ctx.load_labware(tipsbox, '7')
        samples_plate_1 = ctx.load_labware(samples_plate_type, '1')
        final_plate_1 = ctx.load_labware(final_plate_type, '4')
        reservoir_1 = ctx.load_labware(reservoir_type, '3')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        # Load Instrument
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9, transfer_tiprack_1])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1:last_column_plate_1]
        plates = [samples_P1]
        all_samples = [well for plate in plates for well in plate]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1:last_column_plate_1]
        final_plates = [final_plate_01]
        all_final_plates = [well for plate in final_plates for well in plate]

        transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        transfer_tipracks = [transfer_tiprack_01]
        shared_tip = transfer_tiprack_01[0]                   # Tip of the first sample column of plate 1: used for Tris, CTAB, SDS and the transfer of that column

        reservoir_01 = reservoir_1.wells()[0]


        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1'
        tipracks_sites = '5 & 7'
        reservoir_site = '3'
        final_sites = '4'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')
        ctx.pause(comment_beginning)
        tris_step(samples_sites, tipracks_sites, reservoir_site)

        ctx.pause('''Centrifugate the plate (6000rpm, 5s), seal plate and grind samples on a tyssus-lyser machine''')
        ctx.pause(comment_spinDown)
        ctx.pause(comment_CTAB_reservoir(samples_sites, reservoir_site))
        ctx.pause('''START post-grinding CTAB Extraction buffer dispensing to samples on site 1''')

        ExtractionBuffer_dispense()

        ctx.pause(comment_incubation)
        ctx.pause(comment_SDS_reservoir(samples_sites, reservoir_site))
        ctx.pause(comment_start_SDS)

        SDS_dispense()

        ctx.pause(comment_vortex)
        ctx.pause(comment_SDS_centrifugation)

        ctx.pause('''When centrifugation is done, remove the sealing tape, place the samples plate back on site 1 and place an empty plate (1.0ml 96-Deep well) on site 4 (label the plate)''')
        time_estimation = str(truncate(time_supernatant_transfer * total_number_of_columns / 60, 1))
        ctx.pause(comment_start_Supernatant_transfer(time_estimation))

        for samples, final, tiprack in zip(plates, final_plates, transfer_tipracks):
            Supernatant_transfer(samples, final, tiprack)

        ctx.pause('''Remove the SDS reservoir on site 3 and place cold Isopropanol reservoir on site 3''')
        ctx.pause('''START Isopropanol dispensing to plate on site 4''')

        isopropanol_dispensing()

        ctx.pause(comment_isopropanol_storage(final_sites))
        ctx.pause('''Centrifugate the plate on site 4 (10min, 6000 rpm)''')


        # Evaluating if the Isopropanol discarding is done by plate inversion or py pipetting off
        if pipetteOff_isopropanol == True:
            ctx.pause('''When centrifugation is done, place the plate back to site 4''')
            time_estimation = str(truncate(time_isopropanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Isopropanol_discarding(time_estimation))

            for final, tiprack in zip(final_plates, transfer_tipracks):
                isopropanol_discarding(final, tiprack)

        if pipetteOff_isopropanol == False:
            ctx.pause('''Gently invert the plate to poor off the supernatant then centrifuge the plate (6000rpm, 10sec)''')
            ctx.pause('''Place plate back to site 4''')

        ctx.pause('''Remove Isopropanol reservoir on site 3, add Ethanol 70 percent reservoir to site 3''')
        ctx.pause('''START Ethanol dispensing to plate on site 4''')

        ethanol_dispensing()

        ctx.pause('''Centrifugate the plate for 10 minutes at 6000 rpm''')

        # Ethanol discarding method (by inversion or py pipetting off)
        if pipetteOff_ethanol == True:
            ctx.pause('''When centrifugation is done, place the plate back on site 4''')
            time_estimation = str(truncate(time_ethanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Ethanol_discarding(time_estimation))
            for final, tiprack in zip(final_plates, transfer_tipracks):
                ethanol_discarding(final, tiprack)
        if pipetteOff_ethanol == False:
            ctx.pause('''Gently invert the plate to poor off the supernatant then centrifuge the plate (6000rpm, 10sec)''')

        ctx.pause('''Evaporate ethanol (20min, 45C). Remove and clean tiprack on site 7 (place tips in trash)''')
        ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 3 and place Elution buffer on site 3''')
        ctx.pause('''When evaporation is done, place plate back to site 4''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

###############################          ####
#                             #        ##    ##
# TWO plates 96-well protocol #             ##
#                             #           ##
###############################         #######

    elif number_of_plates_to_extract == 2 :

        # Load Labware
        tiprack_9 = ctx.load_labware(tipsbox, '10')
        transfer_tiprack_1 = ctx.load_labware(tipsbox, '7')
        transfer_tiprack_2 = ctx.load_labware(tipsbox, '8')
        samples_plate_1 = ctx.load_labware(samples_plate_type, '1')
        samples_plate_2 = ctx.load_labware(samples_plate_type, '2')
        final_plate_1 = ctx.load_labware(final_plate_type, '4')
        final_plate_2 = ctx.load_labware(final_plate_type, '5')
        reservoir_1 = ctx.load_labware(reservoir_type, '3')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        # Load Instrument
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9, transfer_tiprack_1, transfer_tiprack_2])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        plates = [samples_P1, samples_P2]
        all_samples = [well for plate in plates for well in plate]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plates = [final_plate_01, final_plate_02]
        all_final_plates = [well for plate in final_plates for well in plate]

        transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        transfer_tipracks = [transfer_tiprack_01, transfer_tiprack_02]
        shared_tip = transfer_tiprack_01[0]                   # Tip of the first sample column of plate 1: used for Tris, CTAB, SDS and the transfer of that column

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1 & 2'
        tipracks_sites = '7, 8 & 10'
        reservoir_site = '3'
        final_sites = '4 & 5'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')
        ctx.pause(comment_beginning)
        tris_step(samples_sites, tipracks_sites, reservoir_site)

        ctx.pause('''Grind samples on a tyssus-lyser machine''')
        ctx.pause(comment_spinDown)
        ctx.pause(comment_CTAB_reservoir(samples_sites, reservoir_site))
        ctx.pause('''START dispensing of CTAB Extraction buffer to samples''')

        ExtractionBuffer_dispense()

        ctx.pause(comment_incubation)
        ctx.pause(comment_SDS_reservoir(samples_sites, reservoir_site))
        ctx.pause(comment_start_SDS)

        SDS_dispense()

        ctx.pause(comment_vortex)
        ctx.pause(comment_SDS_centrifugation)

        ctx.pause('''When centrifugation is done, remove the sealing tape, place the sample plates back to respective sites 1 & 2 and place empty plates (1.0ml 96-Deep well) on sites 4 and 5 (label the plates)''')

        time_estimation = str(truncate(time_supernatant_transfer * total_number_of_columns / 60, 1))
        ctx.pause(comment_start_Supernatant_transfer(time_estimation))

        for samples, final, tiprack in zip(plates, final_plates, transfer_tipracks):
            Supernatant_transfer(samples, final, tiprack)

        ctx.pause('''Remove the SDS reservoir on site 3 and place cold Isopropanol reservoir on site 3''')
        ctx.pause('''START Isopropanol dispensing to plates on site 4 & 5''')

        isopropanol_dispensing()

        ctx.pause(comment_isopropanol_storage(final_sites))
        ctx.pause('''Centrifugate the plates on sites 4 & 5 (10min, 6000 rpm)''')


        # Evaluating if the Isopropanol discarding is done by plate inversion or py pipetting off
        if pipetteOff_isopropanol == True:
            ctx.pause('''When centrifugation is done, place the plate back to respective sites 4 & 5''')
            time_estimation = str(truncate(time_isopropanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Isopropanol_discarding(time_estimation))

            for final, tiprack in zip(final_plates, transfer_tipracks):
                isopropanol_discarding(final, tiprack)

        if pipetteOff_isopropanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates 10s''')
            ctx.pause('''Place plates back to respective sites 4 & 5''')


        ctx.pause('''Remove Isopropanol reservoir on site 3, add Ethanol 70 percent reservoir to site 3''')
        ctx.pause('''START Ethanol dispensing to plates on site 4 & 5''')

        ethanol_dispensing()

        ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')

        # Ethanol discarding method (by inversion or py pipetting off)
        if pipetteOff_ethanol == True:
            ctx.pause('''When centrifugation is done, place the plates back to respective sites 4 & 5''')
            time_estimation = str(truncate(time_ethanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Ethanol_discarding(time_estimation))
            for final, tiprack in zip(final_plates, transfer_tipracks):
                ethanol_discarding(final, tiprack)
        if pipetteOff_ethanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

        ctx.pause('''Evaporate ethanol (20min, 45C). Remove and clean tipracks on sites 7 & 8 (place tips in trash)''')
        ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 3 and place Elution buffer on site 3''')
        ctx.pause('''When evaporation is done, place plates back to respective sites 4 & 5''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

#################################            ###
#                               #           #  ##
# THREE plates 96-well protocol #             ##
#                               #           #  ##
#################################            ###

    elif number_of_plates_to_extract == 3 :

        # Load Labware -- every labware is on the deck from the start, nothing has to be moved
        tiprack_9 = ctx.load_labware(tipsbox, '11')
        transfer_tiprack_1 = ctx.load_labware(tipsbox, '7')
        transfer_tiprack_2 = ctx.load_labware(tipsbox, '8')
        transfer_tiprack_3 = ctx.load_labware(tipsbox, '9')
        samples_plate_1 = ctx.load_labware(samples_plate_type, '1')
        samples_plate_2 = ctx.load_labware(samples_plate_type, '2')
        samples_plate_3 = ctx.load_labware(samples_plate_type, '3')
        final_plate_1 = ctx.load_labware(final_plate_type, '4')
        final_plate_2 = ctx.load_labware(final_plate_type, '5')
        final_plate_3 = ctx.load_labware(final_plate_type, '6')
        reservoir_1 = ctx.load_labware(reservoir_type, '10')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        # Load Instrument
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9, transfer_tiprack_1, transfer_tiprack_2, transfer_tiprack_3])
        p300.default_speed = 200

        # Subset only the columns with samples in your plates
        samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        plates = [samples_P1, samples_P2, samples_P3]
        all_samples = [well for plate in plates for well in plate]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plates = [final_plate_01, final_plate_02, final_plate_03]
        all_final_plates = [well for plate in final_plates for well in plate]

        transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        transfer_tipracks = [transfer_tiprack_01, transfer_tiprack_02, transfer_tiprack_03]
        shared_tip = transfer_tiprack_01[0]                   # Tip of the first sample column of plate 1: used for Tris, CTAB, SDS and the transfer of that column

        reservoir_01 = reservoir_1.wells()[0]

        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2 & 3'
        tipracks_sites = '7, 8, 9 & 11'
        reservoir_site = '10'
        final_sites = '4, 5 & 6'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')
        ctx.pause(comment_beginning)
        tris_step(samples_sites, tipracks_sites, reservoir_site)

        ctx.pause('''Grind samples on a tyssus-lyser machine''')
        ctx.pause(comment_spinDown)
        ctx.pause(comment_CTAB_reservoir(samples_sites, reservoir_site))
        ctx.pause('''START CTAB Extraction buffer dispensing to samples on sites 1, 2 and 3''')

        ExtractionBuffer_dispense()

        ctx.pause(comment_incubation)
        ctx.pause(comment_SDS_reservoir(samples_sites, reservoir_site))
        ctx.pause(comment_start_SDS)

        SDS_dispense()

        ctx.pause(comment_vortex)
        ctx.pause(comment_SDS_centrifugation)

        ctx.pause('''When centrifugation is done, remove the sealing tape, place the sample plates back to respective sites 1, 2 & 3 and place empty plates (1.0ml 96-Deep well) on sites 4, 5 & 6 (label the plates)''')

        time_estimation = str(truncate(time_supernatant_transfer * total_number_of_columns / 60, 1))
        ctx.pause(comment_start_Supernatant_transfer(time_estimation))

        for samples, final, tiprack in zip(plates, final_plates, transfer_tipracks):
            Supernatant_transfer(samples, final, tiprack)

        ctx.pause('''Remove the SDS reservoir on site 10 and place cold Isopropanol reservoir on site 10''')
        ctx.pause('''START Isopropanol dispensing to plates on site 4, 5 & 6''')

        isopropanol_dispensing()

        ctx.pause(comment_isopropanol_storage(final_sites))
        ctx.pause('''Centrifugate the plates on sites 4, 5 & 6 (10min, 6000 rpm)''')

        # Evaluating if the Isopropanol discarding is done by plate inversion or py pipetting off
        if pipetteOff_isopropanol == True:
            ctx.pause('''When centrifugation is done, place the plate back to respective sites 4, 5 & 6''')
            time_estimation = str(truncate(time_isopropanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Isopropanol_discarding(time_estimation))

            for final, tiprack in zip(final_plates, transfer_tipracks):
                isopropanol_discarding(final, tiprack)

        if pipetteOff_isopropanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates 10s''')
            ctx.pause('''Place plates back to respective sites 4, 5 & 6''')

        ctx.pause('''Remove Isopropanol reservoir on site 10, add Ethanol 70 percent reservoir to site 10''')
        ctx.pause('''START Ethanol dispensing to plates on site 4, 5, 6''')

        ethanol_dispensing()

        ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')

        # Ethanol discarding method (by inversion or py pipetting off)
        if pipetteOff_ethanol == True:
            ctx.pause('''When centrifugation is done, place the plates back to respective sites 4, 5 & 6''')
            time_estimation = str(truncate(time_ethanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Ethanol_discarding(time_estimation))
            for final, tiprack in zip(final_plates, transfer_tipracks):
                ethanol_discarding(final, tiprack)
        if pipetteOff_ethanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

        ctx.pause('''Evaporate ethanol (20min, 45C). Remove and clean tipracks on sites 7, 8 & 9 (place tips in trash)''')
        ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 10 and place Elution buffer on site 10''')
        ctx.pause('''When evaporation is done, place plates back to respective sites 4, 5 & 6''')
        ctx.pause('''START Elution buffer dispensing''')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')

#################################             ##    ##
#                               #             ##    ##
# FOUR plates 96-well protocol  #             ########
#                               #                   ##
#################################                   ##

    elif number_of_plates_to_extract == 4 :

        # Load Labware
        tiprack_9 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK)  # Placed on site 3 for the Isopropanol, Ethanol and Elution buffer steps
        transfer_tiprack_1 = ctx.load_labware(tipsbox, '8')          # On the deck from the start: its first column tip is used for Tris, CTAB and SDS
        transfer_tiprack_2 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK)
        transfer_tiprack_3 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK)
        transfer_tiprack_4 = ctx.load_labware(tipsbox, protocol_api.OFF_DECK)
        samples_plate_1 = ctx.load_labware(samples_plate_type, '1')
        samples_plate_2 = ctx.load_labware(samples_plate_type, '2')
        samples_plate_3 = ctx.load_labware(samples_plate_type, '3')
        samples_plate_4 = ctx.load_labware(samples_plate_type, '7')
        final_plate_1 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK)
        final_plate_2 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK)
        final_plate_3 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK)
        final_plate_4 = ctx.load_labware(final_plate_type, protocol_api.OFF_DECK)
        reservoir_1 = ctx.load_labware(reservoir_type, '11')
        trash = ctx.fixed_trash                                # API 2.16+: this is a TrashBin, not a Labware

        # Load Instrument
        p300 = ctx.load_instrument('p300_multi_gen2', 'left', tip_racks=[tiprack_9, transfer_tiprack_1, transfer_tiprack_2, transfer_tiprack_3, transfer_tiprack_4])
        p300.default_speed = 200

        # Subseting only the columns with samples in your plates
        samples_P1 = samples_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        samples_P2 = samples_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        samples_P3 = samples_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        samples_P4 = samples_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        plates = [samples_P1, samples_P2, samples_P3, samples_P4]
        all_samples = [well for plate in plates for well in plate]

        final_plate_01 = final_plate_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        final_plate_02 = final_plate_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        final_plate_03 = final_plate_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        final_plate_04 = final_plate_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        final_plates = [final_plate_01, final_plate_02, final_plate_03, final_plate_04]
        all_final_plates = [well for plate in final_plates for well in plate]

        transfer_tiprack_01 = transfer_tiprack_1.rows()[0][first_column_plate_1 - 1 : last_column_plate_1]
        transfer_tiprack_02 = transfer_tiprack_2.rows()[0][first_column_plate_2 - 1 : last_column_plate_2]
        transfer_tiprack_03 = transfer_tiprack_3.rows()[0][first_column_plate_3 - 1 : last_column_plate_3]
        transfer_tiprack_04 = transfer_tiprack_4.rows()[0][first_column_plate_4 - 1 : last_column_plate_4]
        transfer_tipracks = [transfer_tiprack_01, transfer_tiprack_02, transfer_tiprack_03, transfer_tiprack_04]
        shared_tip = transfer_tiprack_01[0]                   # Tip of the first sample column of plate 1: used for Tris, CTAB, SDS and the transfer of that column

        reservoir_01 = reservoir_1.wells()[0]


        #############################################################################################################
        #                                           DNA extraction actions
        #############################################################################################################

        samples_sites = '1, 2, 3 & 7'
        tipracks_sites = '8'
        reservoir_site = '11'
        final_sites = '4, 5, 6 & 10'

        ctx.pause(comment_reagents_1(Metabisulfite, PVPK29, StockLysisSolution_A, StockLysisSolution_B, Sarkosyl, Rnase))
        ctx.pause(comment_reagents_2())
        ctx.pause('''Place full Isopropanol reservoir at -20°C''')
        ctx.pause(comment_beginning)
        tris_step(samples_sites, tipracks_sites, reservoir_site)

        ctx.pause('''Grind samples on a tyssus-lyser machine''')
        ctx.pause(comment_spinDown)
        ctx.pause(comment_CTAB_reservoir(samples_sites, reservoir_site))
        ctx.pause('''START post-grinding CTAB Extraction buffer dispensing''')

        ExtractionBuffer_dispense()

        ctx.pause(comment_incubation)
        ctx.pause(comment_SDS_reservoir(samples_sites, reservoir_site))
        ctx.pause(comment_start_SDS)

        SDS_dispense()

        ctx.pause(comment_vortex)
        ctx.pause(comment_SDS_centrifugation)

        ctx.pause('''Place a new tiprack on site 9 and empty plates (96-Deep wells) on sites 4, 5, 6 & 10 (identify the plates and mark site number)''')

        ctx.move_labware(labware = transfer_tiprack_2, new_location = 9)
        ctx.move_labware(labware = final_plate_1, new_location = 4)
        ctx.move_labware(labware = final_plate_2, new_location = 5)
        ctx.move_labware(labware = final_plate_3, new_location = 6)
        ctx.move_labware(labware = final_plate_4, new_location = 10)

        ctx.pause('''When centrifugation is done, remove the sealing tape and place the Sample plates back to respective sites 1, 2, 3 & 7''')

        # Redefining vectors since we have only two tipracks on the deck
        plates = [samples_P1, samples_P2]
        final_plates =[final_plate_01, final_plate_02]
        transfer_tipracks = [transfer_tiprack_01, transfer_tiprack_02]

        time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_1 + number_of_columns_plate_2) / 60, 1))
        ctx.pause(comment_start_Supernatant_transfer(time_estimation))

        for samples, final, tiprack in zip(plates, final_plates, transfer_tipracks):
            Supernatant_transfer(samples, final, tiprack)

        ctx.pause('''Remove Samples plates on sites 1 & 2 and place new tipracks on sites 1 & 2''')

        for plate in [samples_plate_1, samples_plate_2]:
            ctx.move_labware(labware = plate, new_location = protocol_api.OFF_DECK)

        ctx.move_labware(labware = transfer_tiprack_3, new_location = 2)
        ctx.move_labware(labware = transfer_tiprack_4, new_location = 1)

        time_estimation = str(truncate(time_supernatant_transfer * (number_of_columns_plate_3 + number_of_columns_plate_4) / 60, 1))
        ctx.pause(comment_start_Supernatant_transfer(time_estimation))

        # Redefining vectors since we have only two tipracks on the deck
        plates = [samples_P3, samples_P4]
        final_plates =[final_plate_03, final_plate_04]
        transfer_tipracks = [transfer_tiprack_03, transfer_tiprack_04]

        for samples, final, tiprack in zip(plates, final_plates, transfer_tipracks):
            Supernatant_transfer(samples, final, tiprack)


        for plate in [samples_plate_3, samples_plate_4]:
            ctx.move_labware(labware = plate, new_location = protocol_api.OFF_DECK)

        # Redefining plate vectors
        final_plates =[final_plate_01, final_plate_02, final_plate_03, final_plate_04]
        transfer_tipracks = [transfer_tiprack_01, transfer_tiprack_02, transfer_tiprack_03, transfer_tiprack_04]

        ctx.pause('''Remove plates on sites 3 & 7 and place a new tiprack on site 3''')
        ctx.move_labware(labware = tiprack_9, new_location = 3)

        ctx.pause('''Remove the SDS reservoir on site 11 and place cold Isopropanol reservoir on site 11''')
        ctx.pause('''START Isopropanol dispensing to plates on sites 4, 5, 6 & 10''')

        isopropanol_dispensing()

        ctx.pause(comment_isopropanol_storage(final_sites))
        ctx.pause('''Centrifugate the plates on sites 4, 5, 6 & 10 (10min, 6000 rpm)''')

        # Evaluating if the Isopropanol discarding is done by plate inversion or py pipetting off
        if pipetteOff_isopropanol == True:
            ctx.pause('''When centrifugation is done, place the plate back to respective sites 4, 5, 6 & 10''')
            time_estimation = str(truncate(time_isopropanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Isopropanol_discarding(time_estimation))

            for final, tiprack in zip(final_plates, transfer_tipracks):
                isopropanol_discarding(final, tiprack)

        if pipetteOff_isopropanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates 10s''')
            ctx.pause('''Place plates back to respective sites 4, 5, 6 & 10''')

        ctx.pause('''Remove Isopropanol reservoir on site 11 and place 70 percent Ethanol reservoir to site 11''')
        ctx.pause('''START Ethanol dispensing to plates on site 4, 5, 6 & 10''')

        ethanol_dispensing()

        ctx.pause('''Centrifugate the plates for 10 minutes at 6000 rpm''')

        # Ethanol discarding method (by inversion or py pipetting off)
        if pipetteOff_ethanol == True:
            ctx.pause('''When centrifugation is done, place the plates back to respective sites 4, 5, 6 & 10''')
            time_estimation = str(truncate(time_ethanol_discarding * total_number_of_columns / 60, 1))
            ctx.pause(comment_start_Ethanol_discarding(time_estimation))
            for final, tiprack in zip(final_plates, transfer_tipracks):
                ethanol_discarding(final, tiprack)
        if pipetteOff_ethanol == False:
            ctx.pause('''Gently invert the plates to poor off the supernatant then centrifuge the plates (6000rpm, 10sec)''')

        ctx.pause('''Evaporate ethanol (20min, 45C). Remove and clean tipracks on sites 1, 2, 8 & 9 (place tips in trash)''')
        ctx.pause('''Prepare for Elution buffer dispensing: remove Ethanol reservoir on site 11 and place Elution buffer on site 11''')
        ctx.pause('''When evaporation is done, place plates back to respective sites 4, 5, 6 and 10''')
        ctx.pause('''START Elution buffer dispensing''')

        ctx.comment('\n~~~~~~~~~~~~~~ Dispensing Elution buffer to samples ~~~~~~~~~~~~~~')

        EB_dispense()

        ctx.pause('''Centrifuge plates at 4000rpm 5s. Seal plates with tape and store plates at 4C. DNA extraction completed''')
        ctx.comment('\n~~~~~~~~~~~~~~Protocol Complete~~~~~~~~~~~~~~\n')
