import NumberLex, warnings, csv, re, numpy as np, scipy.optimize as opt; from colorama import Fore; from typing import cast

#matplotlib liberary
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
import matplotlib.patheffects as pe
from matplotlib.text import Text
fig = plt.figure()
ax = fig.add_subplot(111, projection="3d")
fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
plt.show(block=False)

warnings.filterwarnings("ignore", category=RuntimeWarning)

print(Fore.MAGENTA + "Black Hole Engine. Version = 17.677" + Fore.RESET)
print()


bh_name = ""
bh_data = [{}]
fieldnames = []
SUN = 1989000000000000000000000000000
c = 299792458
c2 = 89875517873681764
c3 = 26944002417373989539335912
gravitational_constant = 0.000000000066743
gravitational_radius_saved = False
time_type_list = {"s" : "Second", "m" : "Minute", "h" : "Hour", "d" : "Day", "mn" : "Month", "y" : "Year"}
distance_type_list = {"m" : 1, "km" : 1000, "au" : 149597870700, "ly" : 9460730000000000}
velocity_type_list = {"cm/s" : 0.01, "m/s" : 1, "sos/s" : 343, "km/s" : 1000, "c/s" : 299792458}

length_type_list = [
    (1, lambda l: l * 1000, "MilliMeter"),
    (1000, lambda l: l, "Meter"),
    (149597870700, lambda l: l / 1000, "KiloMeter"),
    (9460730000000000, lambda l: l / 149597870700, "Astronomical Unit"),
    (float("inf"), lambda l: l / 9460730000000000, "Light Year"),
]

speed_type_list = [
    (1, lambda s: s * 100, "cm/s"),
    (100, lambda s: s, "m/s"),
    (1000, lambda s: s / 343, "sos/s"),
    (30000, lambda s: s / 1000, "km/s"),
    (float("inf"), lambda s: s / 299792458, "c")
]

color_hex_list = [
    (0, "1"),
    (1, "1"),
    (2, "2"),
    (3, "3"),
    (4, "4"),
    (5, "5"),
    (6, "6"),
    (7, "7"),
    (8, "8"),
    (9, "9"),
    (10, "A"),
    (11, "B"),
    (12, "C"),
    (13, "D"),
    (14, "E"),
    (15, "F"),
]

def main():
    global bh_name, bh_type_global
    exit_first_loop = 0
    time_type = ""
    distance_type = ""

    #getting black hole name
    bh_name = input(Fore.LIGHTYELLOW_EX + "Your Black Hole Name:\n"
    + Fore.RESET + "==============================\n"
    ">>>").strip()

    #getting black hole type
    while True:
        bh_type = input(Fore.LIGHTYELLOW_EX + "Black Hole Type (schw or kerr):\n"
            + Fore.LIGHTBLACK_EX + "schw or 1 = non-Spinning Black Hole\n"
            "kerr or 2 = Spinning Black Hole\n"
            + Fore.RESET + "==============================\n"
            ">>>").strip()
        if type_check(bh_type) == False:
            continue
        elif type_check(bh_type) == "schw":
            a_star = 0
            print(Fore.LIGHTGREEN_EX + "Type: " + Fore.RESET + "Non-Spinning Black Hole", end="\n")
            print()
            break
        elif type_check(bh_type) == "kerr":
            print(Fore.LIGHTGREEN_EX + "Type: " + Fore.RESET + "Spinning Black Hole", end="\n")
            print()
            break

    #getting black hole's spin parameter
    if bh_type in ("kerr", "2"):
        while True:
            a_star = input(Fore.LIGHTYELLOW_EX + "What is the Dimensionless Spin Parameter (must be between 0 and 1):\n"
                + Fore.LIGHTBLACK_EX + "0 = The Black Hole is Actually a Schwarzschild Black Hole.\n"
                "1 = The Black Hole has the Maximum Theoretical Spin Speed!\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip()

            result = spin_parser(a_star)

            if result[0] == False:
                continue
            elif result[0] == None:
                bh_type = "schw"
                a_star = 0
                print(Fore.LIGHTGREEN_EX + "Type: " + Fore.RESET + "Non-Spinning Black Hole", end="\n")
                print()
                break
            else:
                a_star = result[0]
                velocity = result[1]

            print(Fore.LIGHTGREEN_EX + f"Dimensionless Spin Parameter: {Fore.RESET} {a_star}", end="\n")
            print(Fore.LIGHTGREEN_EX + f"Black Hole Velocity at the Equator: {Fore.RESET} {speed_unit_manager(velocity)}", end="\n")
            print()
            break

    #getting black hole mass
    while True:
        bh_mass = input(Fore.LIGHTYELLOW_EX + "Mass Of The Black Hole:\n"
            + Fore.LIGHTBLACK_EX + "Enter a Number in order to Sun Masses\n"
            "or Add 'kg' at the end\n"
            + Fore.RESET + "==============================\n"
            ">>>").strip().lower()
        
        if mass_parser(bh_mass)[0] == False:
            continue
        else:
            bh_mass = mass_parser(bh_mass)[1]
            black_hole_info_print(bh_type, bh_mass, a_star,*[False] * 5)
            break

    #select, print, and construct custome informations
    bh_info_list = select_bh_info(bh_type)
    black_hole_info_print(bh_type, bh_mass, a_star, *bh_info_list)
    black_hole_construct(bh_type, bh_mass, a_star, *bh_info_list)

    #select, and construct space-time
    st_type_list = select_space_time_type(bh_type)
    space_time_construct(bh_type, bh_mass, a_star, *st_type_list, outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))

    #select, print, and construct photon orbitals
    orbital_list = select_photon_orbitals(bh_type)
    photon_orbitals_info_print(bh_type, bh_mass, a_star, *orbital_list[:2], *orbital_list[3:8], *orbital_list[9:])
    photon_orbitals_construct(bh_type, bh_mass, a_star, *orbital_list)

    #select, print, and construct ISCO orbitals
    orbital_list = select_isco_orbitals(bh_type)
    isco_orbitals_info_print(bh_type, bh_mass, a_star, *orbital_list[:2], *orbital_list[3:8], *orbital_list[9:])
    isco_orbitals_construct(bh_type, bh_mass, a_star, *orbital_list)

    #select, print, and construct matter/light experience
    xp_list = select_object_experience_type(bh_type, bh_mass, a_star)
    object_experience(bh_type, bh_mass, a_star, *xp_list)

    input("Press Enter to exit...")

#getting and checking the black hole's 3 first important parameters
def type_check(bh_type) -> bool | str:
    """
    Validates and Normalizes the black hole type.

    Args:
        bh_type (str): The black hole type. Accepts 'schw' or '1'
                        for a Schwarzschild black hole,
                        and 'kerr' or '2' for a Kerr black hole.

    Returns:
        str: 'schw' if the input represents a Schwarzschild black hole
            or 'kerr' if the input represents a Kerr black hole.
        bool: False if the input is invalid.
    """
    bh_type = bh_type.lower().strip()

    if not bh_type in ["schw", "1", "kerr", "2"]:
        print(f"{Fore.LIGHTCYAN_EX} type_check says:{Fore.LIGHTRED_EX} Incorrect bh_type! must be 'schw | 1' or 'kerr | 2' !")
        print()
    elif bh_type in ["schw", "1"]:
        return "schw"
    elif bh_type in ["kerr", "2"]:
        return "kerr"
    return False

def spin_parser(a_star) -> tuple[None | bool | float, None | bool | float]:
    """
    Validates, parses, and converts the black hole's spin input.

    Args:
        a_star (str): The black hole spin input. Accepts dimensionless
                      spin values, speeds expressed as a fraction of c,
                      or speeds with units of km/s, kms, m/s, or ms.
                      Removes irrelevant characters and identifies the
                      corresponding unit.    

    Returns:
        tuple: A tuple containing:
            float: The dimensionless spin parameter.
            float: The corresponding physical speed in m/s.

        tuple: A tuple contaning:
            (None, None) if the input represents a non-spinning black hole.

        tuple: A tuple contaning:
            (False, None) if the input is invalid or outside the
            allowed scientific range.
    """
    a_star = a_star.lower()
    unit = ""
    velocity = 0

    #zeros
    if re.fullmatch(r"[^1-9c]*", a_star):
        print(Fore.LIGHTGREEN_EX + "by setting the Spin Parameter as Zero, you actually chose a Non_Spinning Black Hole!" + Fore.RESET)
        print()
        return None, None

    #deleting all irrelevant characters except (0-9,.,c,k,m,s,/)
    a_star = re.sub(r"[^0-9.ckms/]", "", a_star)

    #c is in priority
    #if dot exists and c doesn't exists
    if (matches := re.search(r"\.+", a_star)) and not re.search(r"c", a_star) and not re.search(r"(kms|km/s|ms|m/s)", a_star):

        #remove all possible dots after the first one
        a_star = a_star[:matches.start() + 1] + (a_star[matches.start() + 1:].replace(".", ""))

        #remove all characters except dot and numbers
        a_star = re.sub(r"[^0-9.]", "", a_star)

        #if the pattern matches 0.(0-9) or 1.(0*)
        if matches := re.fullmatch(r"([0]*\.[0-9]+|[1]\.*[0]*)", a_star):

            #convert a_star to a float number
            a_star = float(matches.group(0))

            #speed calculations
            velocity = c * (1 - np.sqrt(1 - a_star**2)) / a_star
            return a_star, velocity
        else:
            print(
                f"{Fore.LIGHTCYAN_EX} spin parser says:"
                f"{Fore.LIGHTRED_EX} Incorrect spin! dimensionless spin must be between 0 and 1!"
            )
            print()
            return False, None

    #if dot (exists or not) and c (exists or not)
    elif (matches := re.search(r"\.*", a_star)) and re.search(r"c+", a_star):

        #remove all possible dots after the first one
        a_star = a_star[:a_star.find(".") + 1] + (a_star[a_star.find(".") + 1:].replace(".", ""))

        #remove all possible "c" after the first one
        if matches := re.search(r"c", a_star):
            a_star = a_star[:matches.start() + 1] + (a_star[matches.start() + 1:].replace("c", ""))

        #remove all characters except c, dot, and numbers
        a_star = re.sub(r"[^0-9.c]", "", a_star)

        #if the pattern matches 0.(0-9) or 1.(0*)
        if matches := re.fullmatch(r"(c?[0]*c?\.c?[0-9]+c?|c?[1]c?\.*c?[0]*c?|c?)", a_star):

            if a_star == "c":
                a_star = 1
            else:
                #delete all c from a_star
                a_star = re.sub(r"c", "", a_star)
                #convert a_star to a float number    
                a_star = float(a_star)

            #speed calculations
            velocity = a_star * c
            a_star = (2 * a_star) / (1 + a_star**2)
            return a_star, velocity
        else:
            print(
                f"{Fore.LIGHTCYAN_EX} spin parser says:"
                f"{Fore.LIGHTRED_EX} Incorrect spin! speed must be less or equal to c!"
            )
            print()
            return False, None

    #if there are units ("kms", "km/s", "ms", "m/s", "c")
    else:
        
        if matches := re.search(r"(kms|km/s|ms|m/s)", a_star):

            #remove all possible dots after the first one
            a_star = a_star[:a_star.find(".") + 1] + (a_star[a_star.find(".") + 1:].replace(".", ""))
            
            #store unit in variable
            unit = matches.group(0)

            #remove all characters except [0 - 9]
            a_star = re.sub(r"[^0-9.]", "", a_star)

            match unit:
                case "kms"|"km/s":
                    if re.search(r"\.", a_star):
                        #ensuring that the pattern of speed in km/s or kms matches the speed of light (dot included)
                        matches = re.fullmatch(r"([0]*[0-9]{0,3}\.[0-9]*|[0-2][0-9][0-9][0-6][0-9]{0,2}\.[0-9]*|2997[0-8]?[0-9]?\.[0-9]*|29979[0-1]?\.[0-9]*|299792\.0*(?:[0-9]{0,2}|[0-3][0-9]*|4[0-4][0-9]*|45[0-7][0-9]*|458[0]*))", a_star)
                    else:
                        #ensuring that the pattern of speed in km/s or kms matches the speed of light
                        matches = re.fullmatch(r"([0]*[0-9]{0,3}|[0-2][0-9][0-9][0-6][0-9]{0,2}|2997[0-8]?[0-9]?|29979[0-1]?|299792)", a_star)

                case "ms"|"m/s":
                    if re.search(r"\.", a_star):
                        #ensuring that the pattern of speed in m/s or ms matches the speed of light (dot included)
                        matches = re.fullmatch(r"([0]*[0-9]{0,3}\.[0-9]*|[0-2][0-9][0-9][0-6][0-9]{0,5}\.[0-9]*|2997[0-8]?[0-9]{0,4}\.[0-9]*|29979[0-2]?[0-3]?[0-9]{0,2}\.[0-9]*|2997924[0-4]?[0-9]?\.[0-9]*|29979245[0-7]?\.[0-9]*|299792458\.0*)", a_star)
                    else:
                        #ensuring that the pattern of speed in m/s or ms matches the speed of light
                        matches = re.fullmatch(r"([0]*[0-9]{0,3}|[0-2][0-9][0-9][0-6][0-9]{0,5}|2997[0-8]?[0-9]{0,4}|29979[0-2]?[0-3]?[0-9]{0,2}|2997924[0-4]?[0-9]?|29979245[0-7]?|299792458\.0*)", a_star)

            #convering speed unit to spin parameter
            if matches:
                a_star = float(a_star)

                if unit in ["km/s", "kms"]:
                    velocity = a_star * 1000
                elif unit in ["m/s", "ms"]:
                    velocity = a_star

                if 0 <= velocity <= c:
                    a_star = (2 * (velocity / c)) / (1 + (velocity / c)**2)
                    return a_star, velocity
            else:
                print(
                    f"{Fore.LIGHTCYAN_EX} spin parser says:"
                    f"{Fore.LIGHTRED_EX} Incorrect spin! speed must be less or equal to "
                    f"299,792,458 m/s | 299,792.458 km/s | c!"
                )
                print()
                return False, None
        elif matches := re.search(r"(1+)", a_star):
            if (a_star := int(matches.group(0))) == 1:
            #speed calculations
                velocity = c
                return a_star, velocity
        else:
            print(
                f"{Fore.LIGHTCYAN_EX} spin parser says:"
                f"{Fore.LIGHTRED_EX} Incorrect spin! unit must be either 'km/s' | 'kms' | 'm/s' | 'ms' | 'c'!"
            )
            print()
        return False, None

def mass_parser(bh_mass) -> tuple[bool | float | int, None | int]:
    """
    Validates, parses, and converts the black hole's mass.

    Args:
        bh_mass (str): The black hole mass input. Accepts a numerical
                    value with or without the 'kg' unit.
                    Values without a unit are interpreted as solar masses.

    Returns:
        tuple: A tuple containing:
            float: Mass in solar masses.
            int: Mass in kilograms.

        tuple: A tuple containig:
            (False, None) if the input is empty, contains invalid
            characters, has an unsupported unit, or represents zero mass.
    """
    if bh_mass != "":
        unit = ""

        for i in str(bh_mass):
            if not i.isalnum():
                print(f"{Fore.LIGHTCYAN_EX} mass converter says:{Fore.LIGHTRED_EX} Incorrect mass! cannot have non-alnums!")
                print()
                return False, None
            
            if i.isalpha():
                unit += str(i)

        if unit != "" and unit != "kg":
            print(f"{Fore.LIGHTCYAN_EX} mass converter says:{Fore.LIGHTRED_EX} Incorrect mass unit! must have 'kg' or without unit!")
            print()
            return False, None
        
        elif unit != "" and unit == "kg":
            bh_mass = bh_mass.replace("kg", "")
            if int(bh_mass) == 0:
                print(f"{Fore.LIGHTCYAN_EX} mass converter says:{Fore.LIGHTRED_EX} mass cannot be zero!")
                print()
                return False, None
            
            bh_mass = int(bh_mass)
            solar_mass = bh_mass / SUN

        elif unit == "":
            if int(bh_mass) == 0:
                print(f"{Fore.LIGHTCYAN_EX} mass converter says:{Fore.LIGHTRED_EX} mass cannot be zero!")
                print()
                return False, None
                
            bh_mass = int(bh_mass)
            solar_mass = bh_mass
            bh_mass = bh_mass * SUN
        return solar_mass, bh_mass
    
    else:
        print(f"{Fore.LIGHTCYAN_EX} mass converter says:{Fore.LIGHTRED_EX} mass cannot be empty!")
        print()
        return False, None
    
#selecting which part of the black hole to show
def select_bh_info(bh_type) -> tuple[bool, bool, bool, bool, bool]:
    """
    Collects the user's selections of black hole structures and validates them.

    Args:
        bh_type (str): Gets The validated black hole type ('schw' or 'kerr').
                       Determines which black hole structures are
                       presented to the user for selection.

    Returns:
        tuple: A tuple of 5 Boolean values:
            bool: True if the corresponding selection is 1
                  False if the corresponding selection is 0
    """

    print(Fore.LIGHTYELLOW_EX + "Now Choose which informations of this Black Hole you want to know about!\n"
    + Fore.LIGHTBLACK_EX + "Enter 1 to show and 0 to not show." + Fore.RESET)
    print(Fore.LIGHTYELLOW_EX + "==================================================" + Fore.RESET)
    print()
    match bh_type:
        case "schw" | "1":
            #singularity
            while True:
                singularity = input(Fore.LIGHTYELLOW_EX + "Point Singularity?\n"
                    + Fore.LIGHTBLACK_EX + "a point at the very center of the Black Hole which a function takes an infinite value, especially in space–time when matter is infinitely dense!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not singularity in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if singularity == "1":
                        singularity = True
                    else:
                        singularity = False
                    break

            #inner ergosphere
            inner_ergosphere = False

            #inner event horizon
            inner_event_horizon = False

            #outer event horizon
            while True:
                outer_event_horizon = input(Fore.LIGHTYELLOW_EX + "Outer Event Horizon?\n"
                    + Fore.LIGHTBLACK_EX + "a notional boundary around a black hole beyond which no light or other radiation can escape!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not outer_event_horizon in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    if outer_event_horizon == "1":
                        outer_event_horizon = True
                    else:
                        outer_event_horizon = False
                    break

            #outer ergosphere
            while True:
                outer_ergosphere = input(Fore.LIGHTYELLOW_EX + "Outer Ergosphere?\n"
                    + Fore.LIGHTBLACK_EX + "the region in between the event horizon and the stationary limit.!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not outer_ergosphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    if outer_ergosphere == "1":
                        outer_ergosphere = True
                    else:
                        outer_ergosphere = False
                    break
        
        case "kerr" | "2":
            #singularity
            while True:
                singularity = input(Fore.LIGHTYELLOW_EX + "Ring Singularity?\n"
                    + Fore.LIGHTBLACK_EX + "A ring singularity or ringularity is the gravitational singularity of a rotating black hole, or a Kerr black hole, that is shaped like a ring which a function takes an infinite value, especially in space–time when matter is infinitely dense!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not singularity in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if singularity == "1":
                        singularity = True
                    else:
                        singularity = False
                    break

            #inner ergosphere
            while True:
                inner_ergosphere = input(Fore.LIGHTYELLOW_EX + "Inner Ergosphere?\n"
                    + Fore.LIGHTBLACK_EX + "The inner ergosphere is the region between the inner event horizon and the inner stationary-limit surface of a rotating Kerr black hole. Inside this region, spacetime is strongly affected by frame dragging, making stationary motion relative to distant observers impossible!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not inner_ergosphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if inner_ergosphere == "1":
                        inner_ergosphere = True
                    else:
                        inner_ergosphere = False
                    break

            #inner event horizon
            while True:
                inner_event_horizon = input(Fore.LIGHTYELLOW_EX + "Inner Event Horizon?\n"
                    + Fore.LIGHTBLACK_EX + "The inner event horizon, also known as the Cauchy horizon, is the inner horizon of a rotating Kerr black hole. It marks a boundary beyond which the spacetime geometry prevents initial data from uniquely determining the future evolution of physical fields.\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not inner_event_horizon in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if inner_event_horizon == "1":
                        inner_event_horizon = True
                    else:
                        inner_event_horizon = False
                    break

            #outer event horizon
            while True:
                outer_event_horizon = input(Fore.LIGHTYELLOW_EX + "Outer Event Horizon?\n"
                    + Fore.LIGHTBLACK_EX + "The outer event horizon is the boundary of a black hole beyond which nothing, not even light, can escape to the outside universe. For a rotating Kerr black hole, it is the outermost of the two event horizons and marks the point of no return for infalling objects!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not outer_event_horizon in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if outer_event_horizon == "1":
                        outer_event_horizon = True
                    else:
                        outer_event_horizon = False
                    break

            #outer ergosphere
            while True:
                outer_ergosphere = input(Fore.LIGHTYELLOW_EX + "Outer Ergosphere?\n"
                    + Fore.LIGHTBLACK_EX + "The outer ergosphere is the region between the outer event horizon and the outer stationary-limit surface of a rotating Kerr black hole. Within this region, frame dragging is so strong that no observer can remain stationary relative to distant space!\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not outer_ergosphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_bh_info says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if outer_ergosphere == "1":
                        outer_ergosphere = True
                    else:
                        outer_ergosphere = False
                    break

    #returning results for black hole
    return singularity, inner_ergosphere, inner_event_horizon, outer_event_horizon, outer_ergosphere
        
def black_hole_info_print(bh_type, bh_mass, a_star, singularity, inner_ergosphere, inner_horizon, outer_horizon, outer_ergosphere) -> None:
    """
    Receives the black hole basic information (type, mass, and dimensionless spin parameter)
    and 5 additional boolean flags returned by the function 'select_bh_info()'
    and prints the black hole's statistics selected by the user.

    Args:
        bh_type (str): The pre-validated black hole type. Accepts 'schw'
                for a Schwarzschild black hole, and 'kerr' for a Kerr black hole.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        singularity (bool): Indicates whether the black hole's singularity is selected for display.
        inner_ergosphere (bool): Indicates whether the black hole's inner ergosphere is selected for display.
        inner_horizon (bool): Indicates whether the black hole's inner event horizon is selected for display.
        outer_horizon (bool): Indicates whether the black hole's outer event horizon is selected for display.
        outer_ergosphere (bool): Indicates whether the black hole's outer ergosphere is selected for display.

    Returns:
        None: This function prints the black hole's statistics, including its basic
              properties and the selected structures. It does not return a value
    """
    print()
    print(Fore.BLUE + "==================================================" + Fore.RESET)
    print(Fore.RED + "Your Black Hole Statistics" + Fore.RESET)
    #name
    print(Fore.LIGHTGREEN_EX + "Name: " + Fore.RESET + bh_name, end="\n")
    statistics("Name", bh_name)

    match bh_type:
        case "schw" | "1":
            #type
            print(Fore.LIGHTGREEN_EX + "Type: " + Fore.RESET + "Non-Spinning Black Hole", end="\n")
            statistics("Type", "Non-Spinning Black Hole")

            #dimensionless spin parameter
            print(Fore.LIGHTGREEN_EX + f"Dimensionless Spin Parameter: {Fore.RESET} 0", end="\n")
            statistics("Dimensionless Spin Parameter", "0")
            print(Fore.LIGHTGREEN_EX + f"Black Hole Velocity at the Equator:{Fore.RESET} 0", end="\n")
            statistics("Black Hole Velocity at the Equator", "0")

            #printing in solar mass
            print(Fore.LIGHTGREEN_EX + f"Solar Mass: {Fore.RESET} {bh_mass/SUN:,} Solar Masses!", end="\n")
            statistics("Solar Mass", f"{bh_mass/SUN:,} Solar Masses!")

            if (bh_mass/SUN) < 1:
                print(Fore.LIGHTBLACK_EX + f"Less than one Solar Mass!" + Fore.RESET)
                statistics("Solar Mass in Words", "Less than one Solar Mass!")
            else:
                print(Fore.LIGHTBLACK_EX + f"{NumberLex.mag_caller(str(int(bh_mass/SUN)))} Solar Masses!" + Fore.RESET)
                statistics("Solar Mass in Words", f"{NumberLex.mag_caller(str(int(bh_mass/SUN)))} Solar Masses!")

            #printing in kilograms
            print(Fore.LIGHTGREEN_EX + f"SI Mass{Fore.RESET} {bh_mass:,} KG!", end="\n")
            statistics("SI Mass", f"{bh_mass:,} KG!")

            if bh_mass < 1:
                print(Fore.LIGHTBLACK_EX + f"Less than one KiloGram!" + Fore.RESET)
                statistics("SI Mass in Words", "Less than one KiloGram!")
            else:
                print(Fore.LIGHTBLACK_EX + f"{NumberLex.mag_caller(str(bh_mass))} KiloGrams!" + Fore.RESET)
                statistics("SI Mass in Words", f"{NumberLex.mag_caller(str(bh_mass))} KiloGrams!")

            print(Fore.RED + "----------------------------------------" + Fore.RESET)

            #singularity
            if singularity == True:
                singularity_radius(bh_mass, a_star, True)
                
            #event horizon
            if outer_horizon == True:
                outer_event_horizon_radius(bh_type, bh_mass, 0, np.radians(0), True)

            #ergosphere
            if outer_ergosphere == True:
                print(Fore.LIGHTGREEN_EX + f"Ergosphere at the Equator: {Fore.RESET} Inside the Horizon!", end="\n")
                print(Fore.RED + "----------------------------------------" + Fore.RESET)

        case "kerr" | "2":
            #type
            print(Fore.LIGHTGREEN_EX + "Type: " + Fore.RESET + "Spinning Black Hole", end="\n")
            statistics("Type", "Spinning Black Hole")

            #dimensionless spin parameter
            print(Fore.LIGHTGREEN_EX + f"Dimensionless Spin Parameter: {Fore.RESET} {a_star}", end="\n")
            velocity = spin_parser(str(a_star))[1]
            statistics("Dimensionless Spin Parameter", a_star)
            print(Fore.LIGHTGREEN_EX + f"Black Hole Velocity at the Equator: {Fore.RESET} {speed_unit_manager(velocity)}", end="\n")
            statistics("Black Hole Velocity at the Equator", f"{speed_unit_manager(velocity)}")

            #printing in solar mass
            print(Fore.LIGHTGREEN_EX + f"Solar Mass: {Fore.RESET} {bh_mass/SUN:,} Solar Masses!", end="\n")
            statistics("Solar Mass", f"{bh_mass/SUN:,} Solar Masses!")
            if (bh_mass/SUN) < 1:
                print(Fore.LIGHTBLACK_EX + f"Less than one Solar Mass!" + Fore.RESET)
                statistics("Solar Mass in Words", "Less than one Solar Mass!")
            else:
                print(Fore.LIGHTBLACK_EX + f"{NumberLex.mag_caller(str(int(bh_mass/SUN)))} Solar Masses!" + Fore.RESET)
                statistics("Solar Mass in Words", f"{NumberLex.mag_caller(str(int(bh_mass/SUN)))} Solar Masses!")

            #printing in kilograms
            print(Fore.LIGHTGREEN_EX + f"SI Mass: {Fore.RESET} {bh_mass:,} KG!", end="\n")
            statistics("SI Mass", f"{bh_mass:,} KG!")
            if bh_mass < 1:
                print(Fore.LIGHTBLACK_EX + f"Less than one KiloGram!" + Fore.RESET)
                statistics("SI Mass in Words", "Less than one KiloGram!")
            else:
                print(Fore.LIGHTBLACK_EX + f"{NumberLex.mag_caller(str(bh_mass))} KiloGrams!" + Fore.RESET)
                statistics("SI Mass in Words", f"{NumberLex.mag_caller(str(bh_mass))} KiloGrams!")
            print(Fore.RED + "----------------------------------------" + Fore.RESET)

            #singularity
            if singularity == True:
                singularity_radius(bh_mass, a_star, True)

            #inner ergosphere
            if inner_ergosphere == True:
                #polar radius
                print(Fore.LIGHTMAGENTA_EX + f"Inner Ergosphere At The Poles:", end="\n")
                inner_ergosphere_radius(bh_mass, a_star, np.radians(0), True)

                #equatorial radius
                print(Fore.LIGHTMAGENTA_EX + f"Inner Ergosphere At The Equator:", end="\n")
                inner_ergosphere_radius(bh_mass, a_star, np.radians(90), True)

            #inner horizon
            if inner_horizon == True:
                #polar radius
                print(Fore.LIGHTMAGENTA_EX + f"Inner Event Horizon At The Poles:", end="\n")
                inner_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(0), True)

                #equatorial radius
                print(Fore.LIGHTMAGENTA_EX + f"Inner Event Horizon At The Equator:", end="\n")
                inner_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), True)

            #outer horizon
            if outer_horizon == True:
                #polar radius
                print(Fore.LIGHTMAGENTA_EX + f"Outer Event Horizon At The Poles:", end="\n")
                outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(0), True)

                #equatorial radius
                print(Fore.LIGHTMAGENTA_EX + f"Outer Event Horizon At The Equator:", end="\n")
                outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), True)
                
            #outer ergosphere
            if outer_ergosphere == True:
                #polar radius
                print(Fore.LIGHTMAGENTA_EX + f"Outer Ergosphere At The Poles:", end="\n")
                outer_ergosphere_radius(bh_mass, a_star, np.radians(0), True)

                #equatorial radius
                print(Fore.LIGHTMAGENTA_EX + f"Outer Ergosphere At The Equator:", end="\n")
                outer_ergosphere_radius(bh_mass, a_star, np.radians(90), True)

    print(Fore.BLUE + "==================================================" + Fore.RESET)
    print()

def black_hole_construct(bh_type, bh_mass, a_star, singularity, inner_ergosphere, inner_horizon, outer_horizon, outer_ergosphere) -> None:
    """
    Receives the black hole basic information (type, mass, and dimensionless spin parameter)
    and 5 additional boolean flags returned by the function 'select_bh_info()'
    and constructs the black hole's structures selected by the user by calling the corresponding constructor functions.

    Args:
        bh_type (str): The pre-validated black hole type. Accepts 'schw'
                for a Schwarzschild black hole, and 'kerr' for a Kerr black hole.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        singularity (bool): Indicates whether the black hole's singularity is selected for draw.
        inner_ergosphere (bool): Indicates whether the black hole's inner ergosphere is selected for draw.
        inner_horizon (bool): Indicates whether the black hole's inner event horizon is selected for draw.
        outer_horizon (bool): Indicates whether the black hole's outer event horizon is selected for draw.
        outer_ergosphere (bool): Indicates whether the black hole's outer ergosphere is selected for draw.

    Returns:
        None: This function does not return a value.
    """
    match bh_type:
        case "schw" | "1":
            #singularity
            if singularity == True:
                singularity_draw(bh_mass, a_star, singularity_radius(bh_mass, a_star, False), outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))
                
            #event horizon
            if outer_horizon == True:
                outer_event_horizon_draw(bh_mass, bh_type, a_star, outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))

        case "kerr" | "2":
            #singularity
            if singularity == True:
                singularity_draw(bh_mass, a_star, singularity_radius(bh_mass, a_star, False), outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))

            #inner ergosphere
            if inner_ergosphere == True:
                inner_ergosphere_draw(bh_mass, a_star)

            #inner horizon
            if inner_horizon == True:
                inner_event_horizon_draw(bh_type, bh_mass, a_star, inner_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))

            #inner horizon
            if outer_horizon == True:
                outer_event_horizon_draw(bh_mass, bh_type, a_star, outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False))

            #outer ergosphere
            if outer_ergosphere == True:
                outer_ergosphere_draw(bh_type, bh_mass, a_star)

#selecting the type of space-time to show
def select_space_time_type(bh_type) -> tuple[str | bool, bool, bool, bool, bool]:
    """
    Collects and validates the user's selections for space-time visualization
    and frame-dragging information, including dimensions, flatness, curvature,
    and twisting (for Kerr black holes).

    Args:
        bh_type (str): The validated black hole type ('schw' or 'kerr').
            Determines whether the twisting option is presented to the user.

    Returns:
        tuple: A tuple containing 5 values:
            str or bool: The selected space-time dimension ('2D' or '3D'),
                or False if space-time visualization is disabled.
            bool: Indicates whether flat space-time is selected.
            bool: Indicates whether curved space-time is selected.
            bool: Indicates whether twisted space-time is selected.
            bool: Indicates whether frame-dragging information should be displayed.
    """
    exit_first_loop = 0
    dimension, flat_st, bent_st, twisted_st, frame_dragging_info = (False,) * 5

    print(Fore.LIGHTYELLOW_EX + "Now Choose which type of space-time you want to see!\n"
    + Fore.LIGHTBLACK_EX + "Enter 1|2 to show and 0 to not show." + Fore.RESET)
    print(Fore.LIGHTYELLOW_EX + "==================================================" + Fore.RESET)
    print()

    #choosing dimensions (2D or 3D)
    while True:
        dimension = input(Fore.LIGHTYELLOW_EX + "2D Space-Time or 3D Space_Time?\n"
            + Fore.LIGHTBLACK_EX + "2D Space-Time: A simplified visualization using one spatial "
            "dimension and one time dimension, allowing the curvature of "
            "spacetime to be represented on a two-dimensional diagram.\n"
            "3D Space-Time: An extended visualization using two spatial "
            "dimensions and one time dimension, providing a more detailed "
            "representation of the geometry and curvature of spacetime.\n"
            "Enter 1 to show 2D and 2 to show 3D or 0 to not show.\n"
            + Fore.RESET + "==============================\n"
            ">>>").strip().lower()

        if not dimension in ["0", "1", "2"]:
            print(f"{Fore.LIGHTCYAN_EX} select_space_time_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '2' !")
            print()
            continue
        else:
            print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
            print()
            match dimension:
                case "0":
                    dimension, flat_st, bent_st, twisted_st = (False,) * 4
                    break
                case "1":
                    dimension = "2D"
                case "2":
                    dimension = "3D"
                    
            #flat space-time
            while True:
                flat_st = input(Fore.LIGHTYELLOW_EX + "Flat Space-time?\n"
                    + Fore.LIGHTBLACK_EX + "A flat spacetime is a region of spacetime where there is no significant curvature caused by gravity. It is described by Minkowski spacetime, in which space and time form a four-dimensional geometry with a constant metric.\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                if not flat_st in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_space_time_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                else:
                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                    print()
                    if flat_st == "1":
                        ax.grid(False)
                        flat_st = True
                        #bent space-time
                        while True:
                            bent_st = input(Fore.LIGHTYELLOW_EX + "Bend the Space-time?\n"
                            + Fore.LIGHTBLACK_EX + "A curved spacetime is a region of spacetime where matter and energy distort the geometry of space and time. It is described by general relativity, in which gravity is interpreted as the curvature of spacetime rather than a conventional force.\n"
                            + Fore.RESET + "==============================\n"
                            ">>>").strip().lower()
                            if not bent_st in ["0", "1"]:
                                print(f"{Fore.LIGHTCYAN_EX} select_space_time_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                                print()
                                continue
                            else:
                                print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                                print()
                                if bent_st == "1":
                                    bent_st = True
                                else:
                                    bent_st = False

                                exit_first_loop = 1
                                break
                                
                        #twisted space-time
                        if bh_type in ["kerr", "2"]:
                            while True:
                                twisted_st = input(Fore.LIGHTYELLOW_EX + "Twist the Space-time?\n"
                                + Fore.LIGHTBLACK_EX + "A twisted spacetime refers to spacetime whose geometry is affected not only by curvature, but also by the rotation of a massive object. In general relativity, rotating matter can drag nearby spacetime around with it, producing frame dragging!\n"
                                + Fore.RESET + "==============================\n"
                                ">>>").strip().lower()
                                if not twisted_st in ["0", "1"]:
                                    print(f"{Fore.LIGHTCYAN_EX} select_space_time_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                                    print()
                                    continue
                                else:
                                    print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                                    print()
                                    if twisted_st == "1":
                                        twisted_st = True
                                    else:
                                        twisted_st = False

                                    exit_first_loop = 1
                                    break

                        if exit_first_loop == 1:
                            break
                    else:
                        flat_st = False
                        break
            break

    #frame-dragging info
    if bh_type in ["kerr", "2"]:
        while True:
            frame_dragging_info = input(Fore.LIGHTYELLOW_EX + "Print Frame Dragging Informations?\n"
            + Fore.LIGHTBLACK_EX + "Frame dragging is a phenomenon in which a rotating massive object, such as a Kerr black hole, drags the surrounding spacetime along with its rotation. This effect causes spacetime itself to rotate relative to distant observers, with its angular velocity depending on the object's spin, mass, radial distance, and polar angle.\n"
            + Fore.RESET + "==============================\n"
            ">>>").strip().lower()
            if not frame_dragging_info in ["0", "1"]:
                print(f"{Fore.LIGHTCYAN_EX} select_space_time_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                print()
                continue
            else:
                print(f"{Fore.LIGHTGREEN_EX} Sure! {Fore.RESET}")
                print()
                if frame_dragging_info == "1":
                    frame_dragging_info = True
                else:
                    frame_dragging_info = False
                break

    return dimension, flat_st, bent_st, twisted_st, frame_dragging_info

def space_time_construct(bh_type, bh_mass, a_star, dimension, flat_st, bent_st, twisted_st, frame_dragging_info, event_horizon_radius) -> None:
    """
    Constructs the selected space-time geometry and applies the corresponding
    transformations based on the options returned by 'select_space_time_type()'.
    Also displays frame-dragging information when requested for Kerr black holes.

    Args:
        bh_type (str): The pre-validated black hole type. Accepts 'schw'
            for a Schwarzschild black hole, and 'kerr' for a Kerr black hole.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        dimension (str | bool): The selected space-time dimension ('2D' or '3D'),
            or False if space-time visualization is disabled.
        flat_st (bool): Determines whether flat space-time should be constructed.
        bent_st (bool): Determines whether the space-time should be bent.
        twisted_st (bool): Determines whether the space-time should be twisted.
            This option is applicable to Kerr black holes.
        frame_dragging_info (bool): Determines whether frame-dragging information
            should be calculated and displayed. This option is applicable to
            Kerr black holes.
        event_horizon_radius (float): The radius of the black hole's event horizon.

    Returns:
        None: This function does not return a value.
    """
    #flat space-time
    if flat_st == True:
        space_time = space_time_draw(dimension, event_horizon_radius)

    #bent space-time
    if bent_st == True:
        bent_space_time = bend_space_time(*space_time, dimension, event_horizon_radius)

    #twisted space-time
    if bh_type in ["kerr", "2"] and twisted_st:
        if bent_st == True:
            twist_space_time(bh_mass, a_star, *bent_space_time, dimension, event_horizon_radius)
        else:
            twist_space_time(bh_mass, a_star, *space_time, dimension, event_horizon_radius)

    if bh_type in ["kerr", "2"] and frame_dragging_info:
        frame_dragging_info_print(frame_dragging_angular_velocity(bh_mass, a_star, event_horizon_radius, np.radians(90)), frame_dragging_linear_velocity(bh_mass, a_star, frame_dragging_angular_velocity(bh_mass, a_star, event_horizon_radius, np.radians(90)), event_horizon_radius, np.radians(90)))

#selecting photon orbitals to show
def select_photon_orbitals(bh_type) -> tuple[bool, int, int, bool, int, bool, bool, int, int, bool, int, bool]:
    """
    Collects the user's selections of black hole's photon sphere type and validates them.

    Args:
        bh_type (str): Gets The validated black hole type ('schw' or 'kerr').
                       Determines which photon orbital structures are
                       presented to the user for selection.
    
    Returns:
            tuple: A tuple containing 12 values:
                bool: Indicates whether a single photon ring is selected
                    (or a single co-rotating photon ring for Kerr black holes).
                int: The polar angle of the selected photon ring
                    (when a single photon ring is selected).
                int: The azimuthal angle of the selected photon ring
                    (when a single photon ring is selected).
                bool: Indicates whether multiple photon rings is selected
                    (or multiple co-rotating photon rings for Kerr black holes).
                int: The count of photon rings
                    (or co-rotating photon rings for Kerr black holes)
                    when multiple photon rings is selected.
                bool: Indicates whether the photon sphere is selected
                    (or the co-rotating photon sphere for Kerr black holes).
                bool: Indicates whether a counter-rotating photon ring is selected
                    (for Kerr black holes).
                int: The polar angle of the counter-rotating photon ring
                    (when a single counter-rotating photon ring is selected).
                int: The azimuthal angle of the counter-rotating photon ring
                    (when a single counter-rotating photon ring is selected).
                bool: Indicates whether multiple counter-rotating photon rings
                    is selected (for Kerr black holes).
                int: The number of counter-rotating photon rings
                    (when multiple counter-rotating photon rings are selected).
                bool: Indicates whether the counter-rotating photon sphere
                    is selected (for Kerr black holes).
    """
    exit_first_loop = 0
    co_photon_ring, co_photon_multiple_rings, co_photon_sphere, counter_photon_ring, counter_photon_multiple_rings, counter_photon_sphere = [False] * 6
    co_photon_ring_polar_angle, co_photon_ring_azimuthal_angle, co_photon_multiple_rings_count, counter_photon_ring_polar_angle, counter_photon_ring_azimuthal_angle, counter_photon_multiple_rings_count = [0] * 6
    
    print(Fore.LIGHTYELLOW_EX + "Now Choose which Photon orbitals of this Black Hole you want to show!\n"
    + Fore.LIGHTBLACK_EX + "Enter 1 to show and 0 to not show." + Fore.RESET)
    print(Fore.LIGHTYELLOW_EX + "==================================================" + Fore.RESET)
    print()

    match bh_type:
        case "schw" | "1":
            #photon sphere
            while True:
                photon_sphere = input(Fore.LIGHTYELLOW_EX + "Photon Sphere?\n"
                + Fore.LIGHTBLACK_EX + "A photon sphere is a spherical region of space surrounding a very compact object — like a black hole — where gravity is so intense that light (photons) is forced to travel in a circular orbit!\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()

                if not photon_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0'!")
                    print()
                    continue
                if photon_sphere == "0": break
                while True:
                    photon_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single Photon Ring\n"
                    "2 for Multiple Rings\n"
                    "3 for Full Spherical\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not photon_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match photon_sphere:
                        case "1":
                            co_photon_ring = True
                            while True:
                                try:
                                    co_photon_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_photon_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Photon Ring will be drawn at the Polar Angle of {co_photon_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                            while True:
                                try:
                                    co_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Photon Ring will be drawn at the Azimuthal Angle of {co_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            co_photon_multiple_rings = True
                            while True:
                                try:
                                    co_photon_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= co_photon_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {co_photon_multiple_rings_count} Photon Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    co_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Azimuthal Angle.\n"
                                        + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                        + Fore.RESET + "==============================\n"
                                        ">>>"))
                                    if not 0 <= co_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Photon Rings will be drawn at the Azimuthal Angle of {co_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                        break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            co_photon_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} Photon Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break

        case "kerr" | "2":
            #co-rotating photon ring
            while True:
                photon_sphere = input(Fore.LIGHTYELLOW_EX + "Co-Rotating Photon Sphere?\n"
                + Fore.LIGHTBLACK_EX + "A photon orbit that moves in the same direction as the black hole's rotation. Due to frame dragging, the black hole's spin pulls spacetime around with it, allowing photons to orbit closer to the event horizon.\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()
                if not photon_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                if photon_sphere == "0": break
                while True:
                    photon_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single Co-Photon Ring\n"
                    "2 for Multiple Co-Photon Rings\n"
                    "3 for Full Spherical Co-Photon\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not photon_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match photon_sphere:
                        case "1":
                            co_photon_ring = True
                            while True:
                                try:
                                    co_photon_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-Photon Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_photon_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-Photon Ring will be drawn at the Polar Angle of {co_photon_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    co_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-Photon Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-Photon Ring will be drawn at the Azimuthal Angle of {co_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            co_photon_multiple_rings = True
                            while True:
                                try:
                                    co_photon_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Co-Photon Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= co_photon_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {co_photon_multiple_rings_count} Co-Photon Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    co_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-Photon Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-Photon Rings will be drawn at the Azimuthal Angle of {co_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            co_photon_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} Co-Photon Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break                    
            #counter-rotating photon ring
            while True:
                photon_sphere = input(Fore.LIGHTYELLOW_EX + "Counter-Rotating Photon Sphere?\n"
                + Fore.LIGHTBLACK_EX + "The counter-rotating photon sphere is the unstable circular orbit of light around a rotating black hole where the photon travels opposite to the black hole's spin. Due to frame dragging, it lies farther from the black hole than the co-rotating photon sphere.\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()
                if not photon_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                if photon_sphere == "0": break
                while True:
                    photon_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single Counter-Photon Ring\n"
                    "2 for Multiple Counter-Photon Rings\n"
                    "3 for Full Spherical Counter-Photon\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not photon_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match photon_sphere:
                        case "1":
                            counter_photon_ring = True
                            while True:
                                try:
                                    counter_photon_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-Photon Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_photon_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-Photon Ring will be drawn at the Polar Angle of {counter_photon_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    counter_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-Photon Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-Photon Ring will be drawn at the Azimuthal Angle of {counter_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            counter_photon_multiple_rings = True
                            while True:
                                try:
                                    counter_photon_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Counter-Photon Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= counter_photon_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {counter_photon_multiple_rings_count} Counter-Photon Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                    print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Rings Count! must be between '1' and '9'!")
                                    print()
                                    continue

                            while True:
                                try:
                                    counter_photon_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-Photon Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_photon_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-Photon Rings will be drawn at the Azimuthal Angle of {counter_photon_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_photon_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-Photon Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            counter_photon_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} Counter-Photon Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break      
    return (
        co_photon_ring, 
        co_photon_ring_polar_angle, 
        co_photon_ring_azimuthal_angle,
        co_photon_multiple_rings, 
        co_photon_multiple_rings_count, 
        co_photon_sphere,
        counter_photon_ring, 
        counter_photon_ring_polar_angle,
        counter_photon_ring_azimuthal_angle,
        counter_photon_multiple_rings, 
        counter_photon_multiple_rings_count, 
        counter_photon_sphere
    )

def photon_orbitals_info_print(bh_type, bh_mass, a_star, co_photon_ring, co_photon_ring_polar_angle, co_photon_multiple_rings, co_photon_multiple_rings_count, co_photon_sphere, counter_photon_ring, counter_photon_ring_polar_angle, counter_photon_multiple_rings, counter_photon_multiple_rings_count, counter_photon_sphere) -> None:
    """
    Receives the black hole basic information (type, mass, and dimensionless spin parameter)
    and 10 additional flags returned by the function 'select_photon_orbitals()'
    and prints information about the selected photon orbital structures of a black hole.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which photon orbital structures are printed.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        co_photon_ring (bool): Indicates whether the single photon ring
                               (or co-rotating photon ring for Kerr black holes)
                               is selected.
        co_photon_ring_polar_angle (int): The polar angle of the single photon ring
                                        (co-rotating photon ring for kerr black holes),
                                        in degrees.
        co_photon_multiple_rings (bool): Indicates whether multiple photon rings
                                         (or multiple co-rotating photon rings
                                         for Kerr black holes) is selected.
        co_photon_multiple_rings_count (int): The count of the photon rings
                                              (or co-rotating photon rings
                                              for Kerr black holes) if the multiple rings is selected.
        co_photon_sphere (bool): Indicates whether the photon sphere
                                 (or co-rotating photon sphere for Kerr black holes)
                                 is selected.
        counter_photon_ring (bool): Indicates whether the single counter-rotating photon ring
                                    is selected (for kerr black holes).
        counter_photon_ring_polar_angle (int): The polar angle of the co-rotating photon ring, in degrees
                                            (for kerr black holes)
        counter_photon_multiple_rings (bool): Indicates whether multiple counter-rotating photon rings
                                            is selected (for kerr black holes).
        counter_photon_multiple_rings_count (int): The count of the counter-rotating photon rings
                                                if the multiple rings is selected (for kerr black holes).
        counter_photon_sphere (bool): Indicates whether the counter-rotating
                                      photon sphere is selected
                                      (for Kerr black hole).

    Returns:
        None: This function does not return a value.
    """
    if any([co_photon_ring, co_photon_multiple_rings, co_photon_sphere, counter_photon_ring, counter_photon_multiple_rings, counter_photon_sphere]):
        print()
        print(Fore.BLUE + "==================================================" + Fore.RESET)
        print(Fore.RED + "Your Black Hole Photon Orbitals" + Fore.RESET)

    match bh_type:
        case "schw" | "1":
            #single photon ring
            if co_photon_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Single Photon Ring:", end="\n")

                photon_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(co_photon_ring_polar_angle), True)

            #multiple photon rings
            elif co_photon_multiple_rings == True:
                print(Fore.LIGHTMAGENTA_EX + f"Multiple Photon Rings:", end="\n")

                additional_angle = 180 / co_photon_multiple_rings_count
                angle = 0
                for i in range(co_photon_multiple_rings_count):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(angle), True)
                    angle += additional_angle

            #photon sphere
            elif co_photon_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"Photon Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(angle), True)
                    angle += additional_angle

        case "kerr" | "2":
            #co-rotating single photon ring
            if co_photon_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating Single Photon Ring:", end="\n")

                photon_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(co_photon_ring_polar_angle), True)

            #co-rotating multiple photon rings
            elif co_photon_multiple_rings == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating Multiple Photon Rings:", end="\n")

                additional_angle = 180 / co_photon_multiple_rings_count
                angle = 0
                for i in range(co_photon_multiple_rings_count):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(angle), True)
                    angle += additional_angle

            #co-rotating photon sphere
            elif co_photon_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating Photon Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(angle), True)
                    angle += additional_angle

            #counter-rotating single photon ring
            if counter_photon_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating Single Photon Ring:", end="\n")

                photon_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(counter_photon_ring_polar_angle), True)

            #counter-rotating photon rings
            if counter_photon_multiple_rings == True:

                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating Multiple Photon Rings:", end="\n")

                additional_angle = 180 / counter_photon_multiple_rings_count
                angle = 0
                for i in range(counter_photon_multiple_rings_count):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), True)
                    angle += additional_angle

            #co-rotating photon sphere
            elif counter_photon_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating Photon Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    photon_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), True)
                    angle += additional_angle

def photon_orbitals_construct(bh_type, bh_mass, a_star, co_photon_ring, co_photon_ring_polar_angle, co_photon_ring_azimuthal_angle, co_photon_multiple_rings, co_photon_multiple_rings_count, co_photon_sphere, counter_photon_ring, counter_photon_ring_polar_angle, counter_photon_ring_azimuthal_angle, counter_photon_multiple_rings, counter_photon_multiple_rings_count, counter_photon_sphere) -> None:
    """
    Receives the black hole's basic information (type, mass, and dimensionless spin parameter)
    and 12 additional flags returned by the function 'select_photon_orbitals()',
    then constructs and draws the selected photon orbital structures.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which photon orbital structures are constructed.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        co_photon_ring (bool): Indicates whether the single photon ring
                               (or co-rotating photon ring for Kerr black holes)
                               is selected to draw.
        co_photon_ring_polar_angle (int): The polar angle of the single photon ring
                                        (co-rotating photon ring for kerr black holes),
                                        in degrees.
        co_photon_ring_azimuthal_angle (int): The azimuthal angle of the single photon ring
                                        (co-rotating photon ring for kerr black holes),
                                        in degrees.
        co_photon_multiple_rings (bool): Indicates whether multiple photon rings
                                         (or multiple co-rotating photon rings
                                         for Kerr black holes) is selected to draw.
        co_photon_multiple_rings_count (int): The count of the photon rings
                                              (or co-rotating photon rings
                                              for Kerr black holes) if the multiple rings is selected to draw.
        co_photon_sphere (bool): Indicates whether the photon sphere
                                 (or co-rotating photon sphere for Kerr black holes)
                                 is selected to draw.
        counter_photon_ring (bool): Indicates whether the single counter-rotating photon ring
                                    is selected (for kerr black holes).
        counter_photon_ring_polar_angle (int): The polar angle of the co-rotating photon ring, in degrees
                                            (for kerr black holes)
        counter_photon_ring_azimuthal_angle (int): The azimuthal angle of the counter-rotating photon ring, in degrees
                                            (for kerr black holes)
        counter_photon_multiple_rings (bool): Indicates whether multiple counter-rotating photon rings
                                            is selected to draw (for kerr black holes).
        counter_photon_multiple_rings_count (int): The count of the counter-rotating photon rings
                                                if the multiple rings is selected to draw (for kerr black holes).
        counter_photon_sphere (bool): Indicates whether the counter-rotating
                                      photon sphere is selected to draw
                                      (for Kerr black hole).
    Returns:
        None: This function does not return a value.
    """
    match bh_type:
        case "schw" | "1":
            #single photon ring
            if co_photon_ring == True:
                photon_ring_draw(bh_type, bh_mass, a_star, "", np.radians(co_photon_ring_polar_angle), np.radians(co_photon_ring_azimuthal_angle))
            
            #multiple photon rings
            elif co_photon_multiple_rings == True:
                additional_angle = 180 / co_photon_multiple_rings_count
                angle = 0
                for i in range(co_photon_multiple_rings_count):
                    photon_ring_draw(bh_type, bh_mass, a_star, "", np.radians(angle), np.radians(co_photon_ring_azimuthal_angle))
                    angle += additional_angle

            #photon sphere
            elif co_photon_sphere == True:
                photon_sphere_draw(bh_type, bh_mass, a_star, "")
                
        case "kerr" | "2":
            #co-rotating single photon ring
            if co_photon_ring == True:
                photon_ring_draw(bh_type, bh_mass, a_star, "prograde", np.radians(co_photon_ring_polar_angle), np.radians(co_photon_ring_azimuthal_angle))

            #co-rotating multiple photon rings
            elif co_photon_multiple_rings == True:
                additional_angle = 180 / co_photon_multiple_rings_count
                angle = 0
                for i in range(co_photon_multiple_rings_count):
                    photon_ring_draw(bh_type, bh_mass, a_star, "prograde", np.radians(angle), np.radians(co_photon_ring_azimuthal_angle))
                    angle += additional_angle

            #co-rotating photon sphere
            elif co_photon_sphere == True:
                photon_sphere_draw(bh_type, bh_mass, a_star, "prograde")

            #counter-rotating single photon ring
            if counter_photon_ring == True:
                photon_ring_draw(bh_type, bh_mass, a_star, "retrograde", np.radians(counter_photon_ring_polar_angle), np.radians(counter_photon_ring_azimuthal_angle))


            #counter-rotating multiple photon rings
            elif counter_photon_multiple_rings == True:
                additional_angle = 180 / counter_photon_multiple_rings_count
                angle = 0
                for i in range(counter_photon_multiple_rings_count):
                    photon_ring_draw(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), np.radians(counter_photon_ring_azimuthal_angle))
                    angle += additional_angle

            #counter-rotating photon sphere
            elif counter_photon_sphere == True:
                photon_sphere_draw(bh_type, bh_mass, a_star, "retrograde")

#selecting ISCO orbitals to show
def select_isco_orbitals(bh_type) -> tuple[bool, int, int, bool, int, bool, bool, int, int, bool, int, bool]:
    """
    Collects the user's selections of black hole's ISCO sphere type and validates them.

    Args:
        bh_type (str): Gets The validated black hole type ('schw' or 'kerr').
                       Determines which ISCO orbital structures are
                       presented to the user for selection.
    
    Returns:
            tuple: A tuple containing 12 values:
                bool: Indicates whether a single ISCO ring is selected
                    (or a single co-rotating ISCO ring for Kerr black holes).
                int: The polar angle of the selected ISCO ring
                    (when a single ISCO ring is selected).
                int: The azimuthal angle of the selected ISCO ring
                    (when a single ISCO ring is selected).
                bool: Indicates whether multiple ISCO rings is selected
                    (or multiple co-rotating ISCO rings for Kerr black holes).
                int: The count of ISCO rings
                    (or co-rotating ISCO rings for Kerr black holes)
                    when multiple ISCO rings are selected.
                bool: Indicates whether the ISCO sphere is selected
                    (or the co-rotating ISCO sphere for Kerr black holes).
                bool: Indicates whether a counter-rotating ISCO ring is selected
                    (for Kerr black holes).
                int: The polar angle of the counter-rotating ISCO ring
                    (when a single counter-rotating ISCO ring is selected).
                int: The azimuthal angle of the counter-rotating ISCO ring
                    (when a single counter-rotating ISCO ring is selected).
                bool: Indicates whether multiple counter-rotating ISCO rings
                    is selected (for Kerr black holes).
                int: The number of counter-rotating ISCO rings
                    (when multiple counter-rotating ISCO rings is selected).
                bool: Indicates whether the counter-rotating ISCO sphere
                    is selected (for Kerr black holes).
    """
    exit_first_loop = 0
    co_isco_ring, co_isco_multiple_rings, co_isco_sphere, counter_isco_ring, counter_isco_multiple_rings, counter_isco_sphere = [False] * 6
    co_isco_ring_polar_angle, co_isco_ring_azimuthal_angle, co_isco_multiple_rings_count, counter_isco_ring_polar_angle, counter_isco_ring_azimuthal_angle, counter_isco_multiple_rings_count = [0] * 6
    
    print(Fore.LIGHTYELLOW_EX + "Now Choose which ISCO orbitals of this Black Hole you want to show!\n"
    + Fore.LIGHTBLACK_EX + "Enter 1 to show and 0 to not show." + Fore.RESET)
    print(Fore.LIGHTYELLOW_EX + "==================================================" + Fore.RESET)
    print()

    match bh_type:
        case "schw" | "1":
            #isco sphere
            while True:
                isco_sphere = input(Fore.LIGHTYELLOW_EX + "ISCO Sphere?\n"
                + Fore.LIGHTBLACK_EX + "The innermost stable circular orbit (often called the ISCO) is the smallest marginally stable circular orbit in which a test particle can stably orbit a massive object in general relativity.\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()

                if not isco_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0'!")
                    print()
                    continue
                if isco_sphere == "0": break
                while True:
                    isco_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single ISCO Ring\n"
                    "2 for Multiple Rings\n"
                    "3 for Full Spherical\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not isco_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match isco_sphere:
                        case "1":
                            co_isco_ring = True
                            while True:
                                try:
                                    co_isco_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} ISCO Ring will be drawn at the Polar Angle of {co_isco_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                
                            while True:
                                try:
                                    co_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} ISCO Ring will be drawn at the Azimuthal Angle of {co_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            co_isco_multiple_rings = True
                            while True:
                                try:
                                    co_isco_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= co_isco_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {co_isco_multiple_rings_count} ISCO Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    co_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} ISCO Rings will be drawn at the Azimuthal Angle of {co_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            co_isco_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} ISCO Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break

        case "kerr" | "2":
            #co-rotating isco ring
            while True:
                isco_sphere = input(Fore.LIGHTYELLOW_EX + "Co-Rotating ISCO Sphere?\n"
                + Fore.LIGHTBLACK_EX + "an ISCO orbit that moves in the same direction as the black hole's rotation. Due to frame dragging, the black hole's spin pulls spacetime around with it, allowing matter to orbit closer to the event horizon.\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()
                if not isco_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                if isco_sphere == "0": break
                while True:
                    isco_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single Co-ISCO Ring\n"
                    "2 for Multiple Co-ISCO Rings\n"
                    "3 for Full Spherical Co-ISCO\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not isco_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match isco_sphere:
                        case "1":
                            co_isco_ring = True
                            while True:
                                try:
                                    co_isco_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-ISCO Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-ISCO Ring will be drawn at the Polar Angle of {co_isco_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                
                            while True:
                                try:
                                    co_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-ISCO Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-ISCO Ring will be drawn at the Azimuthal Angle of {co_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            co_isco_multiple_rings = True
                            while True:
                                try:
                                    co_isco_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Co-ISCO Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= co_isco_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {co_isco_multiple_rings_count} Co-ISCO Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue

                            while True:
                                try:
                                    co_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Co-ISCO Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= co_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Co-ISCO Rings will be drawn at the Azimuthal Angle of {co_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Co-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            co_isco_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} Co-ISCO Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break                    
            #counter-rotating isco ring
            while True:
                isco_sphere = input(Fore.LIGHTYELLOW_EX + "Counter-Rotating ISCO Sphere?\n"
                + Fore.LIGHTBLACK_EX + "The counter-rotating ISCO sphere is the unstable circular orbit of matter around a rotating black hole where the matter travels opposite to the black hole's spin. Due to frame dragging, it lies farther from the black hole than the co-rotating ISCO sphere.\n"
                "Enter 1 to show and 0 to not show.\n"
                + Fore.RESET + "==============================\n"
                ">>>").strip().lower()
                if not isco_sphere in ["0", "1"]:
                    print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect entry! must be '1' or '0' !")
                    print()
                    continue
                if isco_sphere == "0": break
                while True:
                    isco_sphere = input(Fore.LIGHTYELLOW_EX + "Choose Type?\n"
                    + Fore.LIGHTBLACK_EX + 
                    "1 for a Single Counter-ISCO Ring\n"
                    "2 for Multiple Counter-ISCO Rings\n"
                    "3 for Full Spherical Counter-ISCO\n"
                    + Fore.RESET + "==============================\n"
                    ">>>").strip().lower()
                    if not isco_sphere in ["1", "2", "3"]:
                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Entry! must be '1' or '2' or '3'!")
                        print()
                        continue
                    match isco_sphere:
                        case "1":
                            counter_isco_ring = True
                            while True:
                                try:
                                    counter_isco_ring_polar_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-ISCO Polar Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 180°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_isco_ring_polar_angle <= 180:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-ISCO Ring will be drawn at the Polar Angle of {counter_isco_ring_polar_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Polar Angle! must be between '0' and '180'!")
                                        print()
                                        continue
                                
                            while True:
                                try:
                                    counter_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-ISCO Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-ISCO Ring will be drawn at the Azimuthal Angle of {counter_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "2":
                            counter_isco_multiple_rings = True
                            while True:
                                try:
                                    counter_isco_multiple_rings_count = int(input(Fore.LIGHTYELLOW_EX + "How Many Counter-ISCO Rings?\n"
                                    + Fore.LIGHTBLACK_EX + "Enter count between 1(for Equator) to 9.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 1 <= counter_isco_multiple_rings_count <= 9:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Rings Count! must be between '1' and '9'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} {counter_isco_multiple_rings_count} Counter-ISCO Rings will be shown! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                    print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Rings Count! must be between '1' and '9'!")
                                    print()
                                    continue

                            while True:
                                try:
                                    counter_isco_ring_azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + "Enter the Counter-ISCO Azimuthal Angle.\n"
                                    + Fore.LIGHTBLACK_EX + "must be between 0° and 360°.\n"
                                    + Fore.RESET + "==============================\n"
                                    ">>>"))
                                    if not 0 <= counter_isco_ring_azimuthal_angle <= 360:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue
                                    else:
                                        print(f"{Fore.LIGHTGREEN_EX} Counter-ISCO Rings will be drawn at the Azimuthal Angle of {counter_isco_ring_azimuthal_angle}°! {Fore.RESET}")
                                        print()
                                    break
                                except ValueError:
                                        print(f"{Fore.LIGHTCYAN_EX} select_isco_orbital says:{Fore.LIGHTRED_EX} Incorrect Counter-ISCO Azimuthal Angle! must be between '0' and '360'!")
                                        print()
                                        continue

                        case "3":
                            counter_isco_sphere = True
                            print(f"{Fore.LIGHTGREEN_EX} Counter-ISCO Sphere will be shown as Full Spherical! {Fore.RESET}")
                            print()
                    exit_first_loop = 1
                    break
                if exit_first_loop == 1:
                    break      
    return (
        co_isco_ring, 
        co_isco_ring_polar_angle,
        co_isco_ring_azimuthal_angle, 
        co_isco_multiple_rings, 
        co_isco_multiple_rings_count, 
        co_isco_sphere,
        counter_isco_ring, 
        counter_isco_ring_polar_angle, 
        counter_isco_ring_azimuthal_angle,
        counter_isco_multiple_rings, 
        counter_isco_multiple_rings_count, 
        counter_isco_sphere
    )    

def isco_orbitals_info_print(bh_type, bh_mass, a_star, co_isco_ring, co_isco_ring_polar_angle, co_isco_multiple_rings, co_isco_multiple_rings_count, co_isco_sphere, counter_isco_ring, counter_isco_ring_polar_angle, counter_isco_multiple_rings, counter_isco_multiple_rings_count, counter_isco_sphere) -> None:
    """
    Receives the black hole basic information (type, mass, and dimensionless spin parameter)
    and 10 additional flags returned by the function 'select_isco_orbitals()'
    and prints information about the selected ISCO orbital structures of a black hole.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which ISCO orbital structures are printed.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        co_ISCO_ring (bool): Indicates whether the single ISCO ring
                               (or co-rotating ISCO ring for Kerr black holes)
                               is selected.
        co_ISCO_ring_polar_angle (int): The polar angle of the single ISCO ring
                                        (co-rotating ISCO ring for kerr black holes),
                                        in degrees.
        co_ISCO_multiple_rings (bool): Indicates whether multiple ISCO rings
                                         (or multiple co-rotating ISCO rings
                                         for Kerr black holes) is selected.
        co_ISCO_multiple_rings_count (int): The count of the ISCO rings
                                              (or co-rotating ISCO rings
                                              for Kerr black holes) if the multiple rings is selected.
        co_ISCO_sphere (bool): Indicates whether the ISCO sphere
                                 (or co-rotating ISCO sphere for Kerr black holes)
                                 is selected.
        counter_ISCO_ring (bool): Indicates whether the single counter-rotating ISCO ring
                                    is selected (for kerr black holes).
        counter_ISCO_ring_polar_angle (int): The polar angle of the co-rotating ISCO ring, in degrees
                                            (for kerr black holes)
        counter_ISCO_multiple_rings (bool): Indicates whether multiple counter-rotating ISCO rings
                                            is selected (for kerr black holes).
        counter_ISCO_multiple_rings_count (int): The count of the counter-rotating ISCO rings
                                                if the multiple rings is selected (for kerr black holes).
        counter_ISCO_sphere (bool): Indicates whether the counter-rotating
                                      ISCO sphere is selected
                                      (for Kerr black hole).

    Returns:
        None: This function does not return a value.
    """
    if any([co_isco_ring, co_isco_multiple_rings, co_isco_sphere, counter_isco_ring, counter_isco_multiple_rings, counter_isco_sphere]):
        print()
        print(Fore.BLUE + "==================================================" + Fore.RESET)
        print(Fore.RED + "Your Black Hole ISCO Orbitals" + Fore.RESET)

    match bh_type:
        case "schw" | "1":
            #single isco ring
            if co_isco_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Single ISCO Ring:", end="\n")

                isco_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(co_isco_ring_polar_angle), True)

            #multiple isco rings
            elif co_isco_multiple_rings == True:
                print(Fore.LIGHTMAGENTA_EX + f"Multiple ISCO Rings:", end="\n")

                additional_angle = 180 / co_isco_multiple_rings_count
                angle = 0
                for i in range(co_isco_multiple_rings_count):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(angle), True)
                    angle += additional_angle

            #isco sphere
            elif co_isco_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"ISCO Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "", np.radians(angle), True)
                    angle += additional_angle

        case "kerr" | "2":
            #co-rotating single isco ring
            if co_isco_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating Single ISCO Ring:", end="\n")

                isco_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(co_isco_ring_polar_angle), True)

            #co-rotating multiple isco rings
            elif co_isco_multiple_rings == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating Multiple ISCO Rings:", end="\n")

                additional_angle = 180 / co_isco_multiple_rings_count
                angle = 0
                for i in range(co_isco_multiple_rings_count):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(angle), True)
                    angle += additional_angle

            #co-rotating isco sphere
            elif co_isco_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"Co-Rotating ISCO Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "prograde", np.radians(angle), True)
                    angle += additional_angle

            #counter-rotating single isco ring
            if counter_isco_ring == True:
                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating Single ISCO Ring:", end="\n")

                isco_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(counter_isco_ring_polar_angle), True)

            #counter-rotating isco rings
            if counter_isco_multiple_rings == True:

                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating Multiple ISCO Rings:", end="\n")

                additional_angle = 180 / counter_isco_multiple_rings_count
                angle = 0
                for i in range(counter_isco_multiple_rings_count):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), True)
                    angle += additional_angle

            #co-rotating isco sphere
            elif counter_isco_sphere == True:
                print(Fore.LIGHTMAGENTA_EX + f"Counter-Rotating ISCO Sphere:", end="\n")

                additional_angle = 180 / 9
                angle = 0
                for i in range(9):
                    isco_sphere_radius(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), True)
                    angle += additional_angle

def isco_orbitals_construct(bh_type, bh_mass, a_star, co_isco_ring, co_isco_ring_polar_angle, co_isco_ring_azimuthal_angle, co_isco_multiple_rings, co_isco_multiple_rings_count, co_isco_sphere, counter_isco_ring, counter_isco_ring_polar_angle, counter_isco_ring_azimuthal_angle, counter_isco_multiple_rings, counter_isco_multiple_rings_count, counter_isco_sphere) -> None:
    """
    Receives the black hole's basic information (type, mass, and dimensionless spin parameter)
    and 12 additional flags returned by the function 'select_isco_orbitals()',
    then constructs and draws the selected ISCO orbital structures.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which ISCO orbital structures are constructed.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        co_ISCO_ring (bool): Indicates whether the single ISCO ring
                               (or co-rotating ISCO ring for Kerr black holes)
                               is selected to draw.
        co_ISCO_ring_polar_angle (int): The polar angle of the single ISCO ring
                                        (co-rotating ISCO ring for kerr black holes),
                                        in degrees.
        co_ISCO_ring_azimuthal_angle (int): The azimuthal angle of the single ISCO ring
                                        (co-rotating ISCO ring for kerr black holes),
                                        in degrees.
        co_ISCO_multiple_rings (bool): Indicates whether multiple ISCO rings
                                         (or multiple co-rotating ISCO rings
                                         for Kerr black holes) is selected to draw.
        co_ISCO_multiple_rings_count (int): The count of the ISCO rings
                                              (or co-rotating ISCO rings
                                              for Kerr black holes) if the multiple rings is selected to draw.
        co_ISCO_sphere (bool): Indicates whether the ISCO sphere
                                 (or co-rotating ISCO sphere for Kerr black holes)
                                 is selected to draw.
        counter_ISCO_ring (bool): Indicates whether the single counter-rotating ISCO ring
                                    is selected (for kerr black holes).
        counter_ISCO_ring_polar_angle (int): The polar angle of the co-rotating ISCO ring, in degrees
                                            (for kerr black holes)
        counter_ISCO_ring_azimuthal_angle (int): The azimuthal angle of the counter-rotating ISCO ring, in degrees
                                            (for kerr black holes)
        counter_ISCO_multiple_rings (bool): Indicates whether multiple counter-rotating ISCO rings
                                            is selected to draw (for kerr black holes).
        counter_ISCO_multiple_rings_count (int): The count of the counter-rotating ISCO rings
                                                if the multiple rings is selected to draw (for kerr black holes).
        counter_ISCO_sphere (bool): Indicates whether the counter-rotating
                                      ISCO sphere is selected to draw
                                      (for Kerr black hole).
    Returns:
        None: This function does not return a value.
    """
    match bh_type:
        case "schw" | "1":
            #single isco ring
            if co_isco_ring == True:
                isco_ring_draw(bh_type, bh_mass, a_star, "", np.radians(co_isco_ring_polar_angle), np.radians(co_isco_ring_azimuthal_angle))
            
            #multiple isco rings
            elif co_isco_multiple_rings == True:
                additional_angle = 180 / co_isco_multiple_rings_count
                angle = 0
                for i in range(co_isco_multiple_rings_count):
                    isco_ring_draw(bh_type, bh_mass, a_star, "", np.radians(angle), np.radians(co_isco_ring_azimuthal_angle))
                    angle += additional_angle

            #isco sphere
            elif co_isco_sphere == True:
                isco_sphere_draw(bh_type, bh_mass, a_star, "")
                
        case "kerr" | "2":
            #co-rotating single isco ring
            if co_isco_ring == True:
                isco_ring_draw(bh_type, bh_mass, a_star, "prograde", np.radians(co_isco_ring_polar_angle), np.radians(co_isco_ring_azimuthal_angle))

            #co-rotating multiple isco rings
            elif co_isco_multiple_rings == True:
                additional_angle = 180 / co_isco_multiple_rings_count
                angle = 0
                for i in range(co_isco_multiple_rings_count):
                    isco_ring_draw(bh_type, bh_mass, a_star, "prograde", np.radians(angle), np.radians(co_isco_ring_azimuthal_angle))
                    angle += additional_angle

            #co-rotating isco sphere
            elif co_isco_sphere == True:
                isco_sphere_draw(bh_type, bh_mass, a_star, "prograde")

            #counter-rotating single isco ring
            if counter_isco_ring == True:
                isco_ring_draw(bh_type, bh_mass, a_star, "retrograde", np.radians(counter_isco_ring_polar_angle), np.radians(counter_isco_ring_azimuthal_angle))


            #counter-rotating single isco rings
            elif counter_isco_multiple_rings == True:
                additional_angle = 180 / counter_isco_multiple_rings_count
                angle = 0
                for i in range(counter_isco_multiple_rings_count):
                    isco_ring_draw(bh_type, bh_mass, a_star, "retrograde", np.radians(angle), np.radians(counter_isco_ring_azimuthal_angle))
                    angle += additional_angle

            #counter-rotating isco sphere
            elif counter_isco_sphere == True:
                isco_sphere_draw(bh_type, bh_mass, a_star, "retrograde")

#selecting object experience to show
def select_object_experience_type(bh_type, bh_mass, a_star) -> tuple[str, float | None, str | None, float | None, float | None, float | None, float | None, float | None, tuple[float, str] | None]:
    """
    Receives the black hole's basic information (type, mass, and dimensionless spin parameter),
    then asks the user to select an object experience type around the black hole,
    whether to calculate time dilation, and collects the required parameters
    for the selected experience.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines whether the black hole is Schwarzschild or Kerr.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.

    Returns:
        tuple: Contains nine values describing the selected experience and its parameters:
               xp_type (str): The selected experience type ('0', '1', '2', '3', or '4').
               distance (float | None): The selected Boyer-Lindquist distance from the black hole.
               direction (str | None): The orbital direction ('prograde' or 'retrograde')
                                       for Kerr black holes.
               s_polar_angle (float | None): The starting polar angle in radians.
               s_azimuthal_angle (float | None): The starting azimuthal angle in radians.
               velocity (float | None): The selected initial velocity for Velocity-Initialized-Fall.
               v_polar_angle (float | None): The velocity's polar angle in radians.
               v_azimuthal_angle (float | None): The velocity's azimuthal angle in radians.
               proper_time (tuple[float, str] | None): The object's entered proper time, represented
                                                     by its numerical value and time unit.
                                                     Returns None if time dilation is not selected.
    """
    distance, direction, s_polar_angle, s_azimuthal_angle, velocity, v_polar_angle, v_azimuthal_angle, proper_time = [None] * 8
    while True:
        xp_type = input(Fore.LIGHTYELLOW_EX + "Choose the type of experience around this Monster!\n"
        + Fore.LIGHTBLACK_EX + "Enter '0' as no experience\n"
        "Enter '1' as Stationary\n"
        "Enter '2' as Orbiting\n"
        "Enter '3' as Free-Fall\n"
        "Enter '4' as Velocity-Initialized-Fall\n"
        + Fore.RESET + "==============================\n"
        ">>>")

        if xp_type not in ["0", "1", "2", "3", "4"]:
            print(f"{Fore.LIGHTCYAN_EX} select_experience_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be in [0, 1, 2, 3, 4]")
            print()
            continue
        else:
            break
    if not xp_type == "0":
        while True:
            _ = input(Fore.LIGHTYELLOW_EX + "Want to also calculate the Time Dilation?\n"
            + Fore.LIGHTBLACK_EX + "Enter '1' as yes or '0' as no\n"
            + Fore.RESET + "==============================\n"
            ">>>")

            if _ not in ["0", "1"]:
                print(f"{Fore.LIGHTCYAN_EX} select_experience_type says:{Fore.LIGHTRED_EX} Incorrect entry! must be '0' or '1'")
                print()
                continue
            else:
                proper_time = get_proper_time(xp_type) if _ == "1" else None
                break
    
    match xp_type:
        case "0":
            pass
        case "1":
            s_polar_angle, s_azimuthal_angle = get_start_coordinates("1")
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            distance = get_distance("1", bh_type, bh_mass, a_star, s_polar_angle, direction)
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
        case "2":
            s_polar_angle, s_azimuthal_angle = get_start_coordinates("2")
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            if bh_type in ["kerr", "2"]:
                direction = get_direction()
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            distance = get_distance("2", bh_type, bh_mass, a_star, s_polar_angle, direction)
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
        case "3":
            s_polar_angle, s_azimuthal_angle = get_start_coordinates("3")
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            distance = get_distance("3", bh_type, bh_mass, a_star, s_polar_angle, direction)
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
        case "4":
            s_polar_angle, s_azimuthal_angle = get_start_coordinates("4")
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            distance = get_distance("4", bh_type, bh_mass, a_star, s_polar_angle, direction)
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            velocity = get_velocity()
            print(Fore.RED + "----------------------------------------" + Fore.RESET)
            v_polar_angle, v_azimuthal_angle = get_velocity_coordinates()
            print(Fore.RED + "----------------------------------------" + Fore.RESET)

    return (
        xp_type,
        distance,
        direction, 
        s_polar_angle, 
        s_azimuthal_angle, 
        velocity, 
        v_polar_angle, 
        v_azimuthal_angle,
        proper_time
    )

def get_start_coordinates(xp_type) -> tuple[float, float]:
    """
    Receives the selected experience type,
    then asks the user to enter the starting polar and azimuthal angles
    and returns them in radians.

    Args:
        xp_type (str): The selected experience type ('1', '2', '3', or '4').
                       Determines the appropriate messages for the selected experience.

    Returns:
        tuple: Contains the starting coordinates in radians:
               polar_angle (float): The starting polar angle, between 0 and 180 degrees,
                                    converted to radians.
               azimuthal_angle (float): The starting azimuthal angle, between 0 and 360 degrees,
                                        converted to radians.
    """
    match xp_type:
        case "1":
            first_polar_message = "in which Polar Angle you want to Stay near this Monster?"
            first_azimuthal_message = "in which Azimuthal Angle you want to Stay near this Monster?"
            second_polar_message = "Stationary Object at the Polar Angle of:"
            second_azimuthal_message = "Stationary Object at the Azimuthal Angle of:"
        case "2":
            first_polar_message = "in which Polar Angle you want to Orbit near this Monster?"
            first_azimuthal_message = "in which Azimuthal Angle you want to Orbit near this Monster?"
            second_polar_message = "Orbiting Object at the Polar Angle of:"
            second_azimuthal_message = "Orbiting Object at the Azimuthal Angle of:"
        case "3" | "4":
            first_polar_message = "in which Polar Angle you want to Fall Toward this Monster?"
            first_azimuthal_message = "in which Azimuthal Angle you want to Fall Toward this Monster?"
            second_polar_message = "Falling Object at the Polar Angle of:"
            second_azimuthal_message = "Falling Object at the Azimuthal Angle of:"
    #get polar angle  
    while True:
        try:
            polar_angle = int(input(Fore.LIGHTYELLOW_EX + f"{first_polar_message}\n"
            + Fore.LIGHTBLACK_EX + "Must be between 0° and 180°\n"
            + Fore.RESET + "==============================\n>>>"))
            if not 0 <= polar_angle <= 180:
                print(f"{Fore.LIGHTCYAN_EX} get_start_coordinates says:{Fore.LIGHTRED_EX} Incorrect Polar Angle! must be between '0' and '180'!")
                print()
                continue

            break

        except ValueError:
            print(f"{Fore.LIGHTCYAN_EX} get_start_coordinates says:{Fore.LIGHTRED_EX} Incorrect Entry! must be number!")
            print()
            continue

    #get azimuthal angle  
    while True:
        try:
            azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + f"{first_azimuthal_message}\n"
            + Fore.LIGHTBLACK_EX + "Must be between 0° and 360°\n" 
            + Fore.RESET + "==============================\n>>>"))
            if not 0 <= azimuthal_angle <= 360:
                print(f"{Fore.LIGHTCYAN_EX} get_start_coordinates says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                print()
                continue

            break

        except ValueError:
            print(f"{Fore.LIGHTCYAN_EX} get_start_coordinates says:{Fore.LIGHTRED_EX} Incorrect Entry! must be number!")
            print()
            continue

    print(f"{Fore.LIGHTGREEN_EX} {second_polar_message} {Fore.RESET}{polar_angle}°.")
    print(f"{Fore.LIGHTGREEN_EX} {second_azimuthal_message} {Fore.RESET}{azimuthal_angle}°.")

    return np.radians(polar_angle), np.radians(azimuthal_angle)

def get_direction() -> str:
    """
    Asks the user to select the orbital direction
    (Prograde or Retrograde) and returns the selected direction.

    Returns:
        str: The selected orbital direction ('prograde' or 'retrograde').
    """
    while True:
        direction = input(Fore.LIGHTYELLOW_EX + f"in which Direction you want to orbit this Monster?\n"
        + Fore.LIGHTBLACK_EX + "Enter '1' as Prograde\n"
        "Enter '2' as Retrograde\n"
        + Fore.RESET + "==============================\n"
        ">>>")

        if direction not in ["1", "2"]:
            print(f"{Fore.LIGHTCYAN_EX} get_experience_type says:{Fore.LIGHTRED_EX} Incorrect Direction! must be '1' or '2'!")
            print()
            continue
        else:
            print(f"{Fore.LIGHTGREEN_EX} Prograde Orbting Object. {Fore.RESET}") if direction == "1" else print(f"{Fore.LIGHTGREEN_EX} Retrograde Orbiting Object. {Fore.RESET}")
            print()
        break
    
    return "prograde" if direction == "1" else "retrograde"

def get_distance(xp_type, bh_type, bh_mass, a_star, s_polar_angle, direction) -> float:
    """
    Receives the selected experience type and the black hole's basic information
    (type, mass, and dimensionless spin parameter),
    along with the object's starting polar angle and orbital direction,
    then asks the user to enter the object's distance from the event horizon
    and returns its Boyer-Lindquist distance from the black hole's center.

    Args:
        xp_type (str): The selected experience type ('1', '2', '3', or '4').
                       Determines the appropriate prompt and minimum safe distance.
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which black hole radius is used in the calculations.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        s_polar_angle (float): The object's starting polar angle in radians.
                               Used to calculate the minimum safe distance.
        direction (str): The orbital direction ('prograde' or 'retrograde').
                         Used to calculate the photon sphere radius for orbiting objects.

    Returns:
        float: The object's Boyer-Lindquist distance from the black hole's center,
               in meters.
    """
    match xp_type:
        case "1":
            first_message = "How near you want to be at the Event Horizon?"
            second_message = "Stationary Object at the Boyer-Lindquist Distance of "
            #calculating minimum safe place outside the ergosphere
            safe_distance = outer_ergosphere_radius(bh_mass, a_star, s_polar_angle, False) - outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False)
            hint_message = (
                f"{Fore.LIGHTYELLOW_EX}Hint : Minimum Safe Boyer-Lindquist Distance from Event Horizon at a Polar Angle of {Fore.LIGHTRED_EX}{int(np.round(np.degrees(s_polar_angle)))}°{Fore.LIGHTYELLOW_EX} should be more than: {Fore.RESET}{length_unit_manager(safe_distance)}.\n"
                f"{Fore.LIGHTYELLOW_EX} Cartesian Equivalent is {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, outer_ergosphere_radius(bh_mass, a_star, s_polar_angle, False), a_star, s_polar_angle) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False), a_star, s_polar_angle))}\n"
                f"{Fore.LIGHTYELLOW_EX}Distance should be greater than the {"Outer Event Horizon" if bh_type in ["schw", "1"] else "Outer Ergosphere"} Radius.{Fore.RESET}"
            ) 
        case "2":
            first_message = "How near you want to orbit around the Event Horizon?"
            second_message = "Orbiting Object at the Boyer-Lindquist Distance of"
            #calculating minimum safe place outside the photon ring
            safe_distance = photon_sphere_radius(bh_type, bh_mass, a_star, direction, s_polar_angle, False) - outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False)
            hint_message = (
                f"{Fore.LIGHTYELLOW_EX}Hint : Minimum Safe Boyer-Lindquist Distance from Event Horizon at a Polar Angle of {Fore.LIGHTRED_EX}{int(np.round(np.degrees(s_polar_angle)))}°{Fore.LIGHTYELLOW_EX} should be more than: {Fore.RESET}{length_unit_manager(safe_distance)}.\n"
                f"{Fore.LIGHTYELLOW_EX} Cartesian Equivalent is {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, photon_sphere_radius(bh_type, bh_mass, a_star, direction, s_polar_angle, False), a_star, s_polar_angle) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False), a_star, s_polar_angle))}\n"
                f"{Fore.LIGHTYELLOW_EX}Distance should be greater than the Photon Ring Radius.{Fore.RESET}"
            )
        case "3":
            first_message = "From which distance you want to fall toward the Event Horizon?"
            second_message = "Falling Object at the Boyer-Lindquist Distance of"
        case "4":
            first_message = "From which distance you want to ignite toward the Event Horizon?"
            second_message = "Speeding Object at the Boyer-Lindquist Distance of"

    while True:
        distance = input(Fore.LIGHTYELLOW_EX + f"{first_message}\n"
        + Fore.LIGHTBLACK_EX + "use 'm' as Meter\n"
        "use 'km' as KiloMeter\n"
        "use 'au' as Astronomical Unit\n"
        "use 'ly' as Light Years\n"
        "or enter without any to use 'm' as default\n"
        f"{hint_message}\n"
        + Fore.RESET + "==============================\n"
        ">>>")
        try:
            distance_type = ""
            for i in distance:
                if i.isalpha():
                    distance_type = distance_type + str(i)
                    distance = distance.replace(i, "")

            #check unit
            if distance_type == "": distance_type = "m"
            if distance_type.lower() not in distance_type_list:
                print(f" {Fore.LIGHTCYAN_EX} get-distance says: {Fore.LIGHTRED_EX} unknown unit type: {Fore.RESET} {distance_type}")
                continue

            if float(distance) < 0:
                print(f" {Fore.LIGHTCYAN_EX} get-distance says: {Fore.LIGHTRED_EX} you CAN NOT be inside the Event Horizon!! {Fore.RESET}")
                distance_type = ""
                print()
                continue

            elif float(distance) == 0:
                print(f" {Fore.LIGHTCYAN_EX} get-distance says: {Fore.LIGHTYELLOW_EX} Warning! you're at the edge of the Event Horizon!!! {Fore.RESET}")                  

            print(f"{Fore.LIGHTGREEN_EX} {second_message}{Fore.RESET} {distance}{distance_type} {Fore.LIGHTGREEN_EX} from the Event Horizon! {Fore.RESET}")
            distance = (float(distance) * distance_type_list[distance_type.lower()]) + outer_event_horizon_radius(bh_type, bh_mass, a_star, "", False)
            print(f"{Fore.LIGHTGREEN_EX} Boyer-Lindquist Distance from the Black Hole's Center: {Fore.RESET}{length_unit_manager(distance)}.")
            break

        except ValueError:
            print(Fore.LIGHTRED_EX + "distance must have number!" + Fore.RESET)
            distance_type = ""
            print()
            continue

    return float(distance)

def get_velocity() -> float:
    """
    Asks the user to enter the object's initial velocity,
    validates the entered value and unit,
    then returns the velocity in meters per second.

    Args:
        None: This function does not take any parameters.

    Returns:
        float: The object's initial velocity in meters per second.
               Accepts the following units: 'cm/s', 'm/s', 'sos/s',
               'km/s', and 'c/s'. Uses 'm/s' as the default unit
               if no unit is specified.
    """
    while True:
        velocity = input(Fore.LIGHTYELLOW_EX + f"Enter your initial velocity.\n"
        + Fore.LIGHTBLACK_EX + "use 'cm/s' as CentiMeter/s\n"
        "use 'm/s' as Meter/s\n"
        "use 'sos/s' as Speed of Sound/s\n"
        "use 'km/s' as KiloMeter/s\n"
        "use 'c/s' as Speed of Light/s\n"
        "or enter without any to use 'm/s' as default\n"
        + Fore.RESET + "==============================\n"
        ">>>")
        try:
            velocity_type = ""
            for i in velocity:
                if i.isalpha():
                    velocity_type = velocity_type + str(i)
                    velocity = velocity.replace(i, "")

            #check unit
            if velocity_type == "": velocity_type = "m/s"
            if velocity_type not in velocity_type_list:
                print(f" {Fore.LIGHTCYAN_EX} get_velocity says: {Fore.LIGHTRED_EX} unknown unit type: {Fore.RESET} {velocity_type}")
                continue

            if float(velocity) <= 0:
                print(f" {Fore.LIGHTCYAN_EX} get_velocity says: {Fore.LIGHTRED_EX} speed can not be Zero or Negative!! {Fore.RESET}")
                velocity_type = ""
                print()
                continue               

            print(f"{Fore.LIGHTGREEN_EX} Your Initial Velocity: {velocity}{velocity_type}! {Fore.RESET}")
            print()
            break

        except ValueError:
            print(Fore.LIGHTRED_EX + "Velocity must have number!" + Fore.RESET)
            velocity_type = ""
            print()
            continue

    return float(velocity) * velocity_type_list[velocity_type]

def get_velocity_coordinates() -> tuple[float, float]:
    """
    Asks the user to enter the initial velocity's polar and azimuthal angles,
    validates the entered values and returns them in radians.

    Args:
        None: This function does not take any parameters.

    Returns:
        tuple: Contains the velocity direction angles in radians:
               polar_angle (float): The velocity's polar angle, between 0 and 180 degrees,
                                    converted to radians.
               azimuthal_angle (float): The velocity's azimuthal angle, between 0 and 360 degrees,
                                        converted to radians.
    """
    #get polar angle  
    while True:
        try:
            polar_angle = int(input(Fore.LIGHTYELLOW_EX + f"in which Polar Angle you want to Initiate your engines?\n"
            + Fore.LIGHTBLACK_EX + "Must be between 0° and 180°\n"))
            if not 0 <= polar_angle <= 180:
                print(f"{Fore.LIGHTCYAN_EX} get_velocity_coordinates says:{Fore.LIGHTRED_EX} Incorrect Polar Angle! must be between '0' and '180'!")
                print()
                continue
            else:
                print(f"{Fore.LIGHTGREEN_EX} you want to start your engines at the Polar Angle of {polar_angle}°! {Fore.RESET}")
                print()
            break

        except ValueError:
            print(f"{Fore.LIGHTCYAN_EX} get_velocity_coordinates says:{Fore.LIGHTRED_EX} Incorrect Entry! must be number!")
            print()
            continue

    #get azimuthal angle  
    while True:
        try:
            azimuthal_angle = int(input(Fore.LIGHTYELLOW_EX + f"in which Azimuthal Angle you want to Initiate your engines?\n"
            + Fore.LIGHTBLACK_EX + "Must be between 0° and 360°\n"))
            if not 0 <= azimuthal_angle <= 360:
                print(f"{Fore.LIGHTCYAN_EX} get_velocity_coordinates says:{Fore.LIGHTRED_EX} Incorrect Azimuthal Angle! must be between '0' and '360'!")
                print()
                continue
            else:
                print(f"{Fore.LIGHTGREEN_EX} you want to start your engines at the Azimuthal Angle of {azimuthal_angle}°! {Fore.RESET}")
                print()
            break

        except ValueError:
            print(f"{Fore.LIGHTCYAN_EX} get_velocity_coordinates says:{Fore.LIGHTRED_EX} Incorrect Entry! must be number!")
            print()
            continue

    return np.radians(polar_angle), np.radians(azimuthal_angle)

def get_proper_time(xp_type) -> tuple[float, str]:  
    """
    Prompts the user to enter the proper time they want an object to
    spend near a black hole, either stationary or in orbit.

    Args:
        xp_type (str): The object's experience type ('1' for stationary
                       or '2' for orbiting). Determines the corresponding
                       action in the input prompt.

    Returns:
        tuple: Contains 2 values:
               proper_time (float): The numerical value of the entered proper time.
               time_unit (str): The selected time unit ('s', 'm', 'h',
                                'd', 'mn', or 'y'). Defaults to 'h'
                                (hours) if no unit is specified.
    """
    match xp_type:
        case "1": text = "stay"
        case "2": text = "orbit"
    while True:
        proper_time = input(Fore.LIGHTYELLOW_EX + f"how long you want to {text} near it?\n"
        + Fore.LIGHTBLACK_EX + "use 's' as Seconds\n"
        "use 'm' as Minutes\n"
        "use 'h' as Hours\n"
        "use 'd' as Days\n"
        "use 'mn' as Months\n"
        "use 'y' as Years\n"
        "or enter without any to use 'h' as default\n"
        + Fore.RESET + "==============================\n"
        ">>>")

        if matches := re.fullmatch(r"([0-9]+)(s|m|h|d|mn|y)?", proper_time):
            proper_time = float(matches.group(1)), "h" if not matches.group(2) else matches.group(2)
            break
        else:
            print(f" {Fore.LIGHTCYAN_EX} get_proper_time says: {Fore.LIGHTRED_EX} Invalid spent time!! {Fore.RESET}")
            print()

            continue

    return proper_time
    
def object_experience(bh_type, bh_mass, a_star, xp_type, distance, direction, s_polar_angle, s_azimuthal_angle, velocity, v_polar_angle, v_azimuthal_angle, proper_time) -> None:
    """
    Receives the black hole's basic information (type, mass, and dimensionless spin parameter),
    along with the selected object experience type and its required parameters,
    then performs the selected object experience around the black hole.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
                       Determines which black hole structure is used.
        bh_mass (int): The pre-validated black hole's mass in kilograms.
        a_star (float): The pre-validated black hole's dimensionless spin parameter.
        xp_type (str): The selected experience type ('1', '2', '3', or '4').
                       Determines which object's experience type is performed.
        distance (float): The object's Boyer-Lindquist distance from the black hole's center,
                          in meters.
        direction (str | None): The orbital direction ('prograde' or 'retrograde')
                                for orbiting objects around Kerr black holes.
        s_polar_angle (float): The object's starting point's polar angle in radians.
        s_azimuthal_angle (float): The object's starting point's azimuthal angle in radians.
        velocity (float | None): The object's initial velocity in meters per second
                                 (for Velocity-Initialized-Fall).
        v_polar_angle (float | None): The initial velocity vector's polar angle in radians
                                      (for Velocity-Initialized-Fall).
        v_azimuthal_angle (float | None): The initial velocity vector's azimuthal angle in radians
                                          (for Velocity-Initialized-Fall).

    Returns:
        None: This function does not return a value.
    """
    print()
    print(Fore.BLUE + "==================================================" + Fore.RESET)

    match xp_type:
        case "1":
            print(Fore.RED + "Stationary Object Statistics" + Fore.RESET)
            stationary_object_xp_info_print(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle, True)
            print()
            stationary_object_xp_draw(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle)
            if not proper_time == None: 
                time_dilation(bh_type, bh_mass, a_star, xp_type, direction, distance, proper_time, s_polar_angle, True)
        case "2":
            print(Fore.RED + "Orbiting Object Statistics" + Fore.RESET)
            object_data = stationary_object_xp_draw(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle)
            orbiting_object_xp_info_print(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, True)
            print()
            if np.isclose(s_polar_angle, np.radians(90)):
                orbiting_object_xp_draw(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, *object_data)
                if not proper_time == None: 
                    time_dilation(bh_type, bh_mass, a_star, xp_type, direction, distance, proper_time, s_polar_angle, True)
                    print()
                object_velocities_print(bh_type, bh_mass, a_star, distance, direction, True, "", "", "", "")
            else:
                distance_array, theta_array, phi_array = orbiting_object_xp_draw(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, *object_data)
                if not proper_time == None: 
                    time_dilation(bh_type, bh_mass, a_star, xp_type, direction, distance, proper_time, s_polar_angle, True)
                    print()
                object_velocities_print(bh_type, bh_mass, a_star, distance, direction, False, s_polar_angle, distance_array, theta_array, phi_array)
        case "3":
            ...
        case "4":
            ...

def object_velocities_print(bh_type, bh_mass, a_star, distance, direction, equatorial_theta, single_theta, distance_array, theta_array, phi_array) -> None:
    """
    Prints the orbital velocity statistics of an object around a black hole.

    Calculates and displays the object's orbital angular velocity, orbital period,
    orbital frequency, coordinate orbital velocity, and local orbital velocity
    based on the black hole's properties and the object's orbital parameters.

    Args:
        bh_type (str): The black hole type ('schw' or 'kerr').
        bh_mass (int): The black hole mass in kilograms.
        a_star (float): The dimensionless spin parameter of the black hole.
        distance (float): The object's orbital radius from the black hole's center, in meters.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        theta (float): The polar angle of the object's position, in radians.

    Returns:
        None: This function prints the calculated orbital statistics and does not
            return a value.
    """
    print(Fore.LIGHTMAGENTA_EX + f"Object's Velocity Statistics:", end="\n")
    print(Fore.RED + "----------------------------------------" + Fore.RESET)
    if equatorial_theta or bh_type in ["schw", "1"]:
        equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, True)
        print()
        orbital_period(equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, False), "", True)
        print()
        orbital_frequensy(equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, False), "", True)
        print()
        coordinate_orbital_velocity(equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, False), distance, True)
        print()
        equatorial_local_orbital_velocity(a_star, outer_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(90), False), equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, False), frame_dragging_angular_velocity(bh_mass, a_star, distance, np.radians(90)), distance, gravitational_radius(bh_mass), True)
    else:
        E, ell, q, radial_stability = spherical_kerr_orbit_constants(bh_mass, a_star, direction, distance, theta_array, True)
        print(non_equatorial_orbital_angular_velocity_conserved_Lz(bh_mass, a_star, direction, ell, distance_array, theta_array, phi_array, True))
        # non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, True)
        # print()
        # orbital_period(non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, False), phi_array, True)
        # print()
        # orbital_frequensy(non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, False), phi_array, True)
        # print()
        # coordinate_orbital_velocity(non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, False), distance, True)
        # print()
        # non_equatorial_local_orbital_velocity(a_star, outer_event_horizon_radius(bh_type, bh_mass, a_star, single_theta, False), non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, False), frame_dragging_angular_velocity(bh_mass, a_star, distance_array, theta_array), distance_array, theta_array, phi_array, gravitational_radius(bh_mass), True)

#converters
def length_unit_manager(item) -> str | None:
    """
    Receives a length value in meters,
    then converts it to the appropriate length unit
    and returns the formatted value with its unit.

    Args:
        item (float): The length value in meters.

    Returns:
        str | None: The formatted length value with its appropriate unit.
                    Returns None if no matching length unit is found.
    """
    for limit, function, unit in length_type_list:
        if item < limit:
            length = function(item)
            return f"{length:,.5f} {unit}"
              
def speed_unit_manager(velocity) -> str | None:
    """
    Receives a velocity value in meters-per-second,
    then converts it to the appropriate speed unit
    and returns the formatted value with its unit.

    Args:
        velocity (float): The velocity value in meters per second.

    Returns:
        str | None: The formatted velocity value with its appropriate unit.
                    Returns None if no matching speed unit is found.
    """
    for limit, function, unit in speed_type_list:
        if velocity < limit:
            value = function(velocity)
            return f"{value:,.9f} {unit}"
    
def cartesian(bh_mass, radius, theta, phi, a_star) -> tuple[float, float, float]:
    """
    Receives the black hole's mass, radial distance, polar and azimuthal angles,
    and dimensionless spin parameter,
    then converts the Boyer-Lindquist coordinates
    into Cartesian coordinates.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        radius (float): The radial distance from the black hole's center in meters.
        theta (float): The polar angle in radians.
        phi (float): The azimuthal angle in radians.
        a_star (float): The black hole's dimensionless spin parameter.

    Returns:
        tuple: Contains the Cartesian coordinates in meters:
               x (float): The Cartesian X coordinate.
               y (float): The Cartesian Y coordinate.
               z (float): The Cartesian Z coordinate.
    """
    a = a_star * gravitational_radius(bh_mass)

    x = np.sqrt((radius ** 2) + (a ** 2)) * np.sin(theta) * np.cos(phi)
    y = np.sqrt((radius ** 2) + (a ** 2)) * np.sin(theta) * np.sin(phi)
    z = radius * np.cos(theta)

    return x, y, z

def cartesian_radius(bh_mass, radius, a_star, theta) -> float:
    """
    Receives the black hole's mass, radial distance,
    dimensionless spin parameter, and polar angle,
    then calculates and returns the Cartesian radial coordinate.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        radius (float): The radial distance from the black hole's center in meters.
        a_star (float): The black hole's dimensionless spin parameter.
        theta (float): The polar angle in radians.

    Returns:
        float: The Cartesian radial coordinate in meters.
    """
    r_cartesian = np.sqrt((radius ** 2) + (((a_star) * (gravitational_radius(bh_mass))) ** 2) * (np.sin(theta) ** 2))
    return r_cartesian

def boyer_lindquist(bh_mass, a_star, cartesian_x, cartesian_y, cartesian_z) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Convert Cartesian coordinates into Boyer-Lindquist coordinates.

    Args:
        bh_mass (float): Mass of the black hole in kilograms.
        a_star (float): Dimensionless spin parameter of the black hole.
        cartesian_x (float): Cartesian X coordinate in meters.
        cartesian_y (float): Cartesian Y coordinate in meters.
        cartesian_z (float): Cartesian Z coordinate in meters.

    Returns:
        tuple:
            containing 3 values:
            r (np.ndarray): An array of radial coordinate in meters.
            theta (np.ndarray): an Array of polar angle in radians.
            phi (np.ndarray): An array of azimuthal angle in radians.
    """
    a = a_star * (gravitational_radius(bh_mass))
    r2 = (cartesian_x ** 2) + (cartesian_y ** 2) + (cartesian_z ** 2)

    q = 0.5 * (r2 - (a ** 2) + np.sqrt((r2 - (a ** 2)) ** 2 + (4 * (a ** 2) * (cartesian_z ** 2))))

    r = np.sqrt(q)
    theta = np.arccos(np.clip(cartesian_z / r, -1.0, 1.0))
    phi = np.arctan2(cartesian_y, cartesian_x)

    return r, theta, phi

#equations
def photon_equation(bh_mass, a_star, radius, direction, i) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    radial coordinate, orbital direction, and inclination angle,
    then calculates and returns the photon orbit equation.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        radius (float): The radial distance from the black hole's center in meters.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        i (float): The inclination angle in radians.

    Returns:
        float: The calculated value of the photon orbit equation.
    """
    match direction:
        case "prograde":
            i = (np.pi / 2) - i
        case "retrograde":
            i = (np.pi / 2) + i

    a = a_star * gravitational_radius(bh_mass)
    m = gravitational_radius(bh_mass)

    if 0 < a_star <= 1:
        xi = (((radius ** 2) * (radius - (3 * m))) + ((a ** 2) * (radius + m))) / (a * (m - radius))
        eta = ((radius ** 3) * ((4 * (a ** 2) * m) - radius * (radius - (3 * m)) ** 2)) / ((a ** 2) * (m - radius) ** 2)
            
        result = np.cos(i) - (xi) / np.sqrt((xi ** 2) + (eta))

    return result

def isco_equation(bh_mass, a_star, radius, direction, i) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    radial distance, orbital direction, and inclination angle,
    then calculates and returns the ISCO equation.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        radius (float): The radial distance from the black hole's center in meters.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        i (float): The inclination angle in radians.

    Returns:
        float: The calculated value of the ISCO equation.
    """
    match direction:
        case "prograde":
            i = (np.pi / 2) - i
        case "retrograde":
            i = (np.pi / 2) + i

    a = a_star * gravitational_radius(bh_mass)
    m = gravitational_radius(bh_mass)

    #Z(r)
    zr = ((radius * (radius - 6 * m)) ** 2) - ((a ** 2) * (((2 * radius) * ((3 * radius) + (14 * m))) - (9 * (a ** 2))))
    #X(r)
    xr = ((a ** 2) * (((a ** 2) * ((3 * (a ** 2)) + ((4 * radius) * ((2 * radius) - (3 * m))))) + ((radius ** 2) * (((15 * radius) * (radius - (4 * m))) + (28 * (m ** 2)))))) - ((6 * (radius ** 4)) * ((radius ** 2) - (4 * (m ** 2))))
    #Y(r)
    yr = ((a ** 4) * ((a ** 4) + ((radius ** 2) * (((7 * radius) * ((3 * radius) - (4 * m))) + (36 * (m ** 2)))))) + (((6 * radius) * (radius - (2 * m))) * ((a ** 6) + ((2 * (radius ** 3)) * (((a ** 2) * ((3 * radius) + (2 * m))) + ((3 * (radius ** 2)) * (radius - (2 * m)))))))

    #S(r)
    result = ((radius ** 8) * zr) + (((a ** 2) * (1 - (np.cos(i) ** 2))) * (((a ** 2) * (1 - (np.cos(i) ** 2)) * yr) - ((2 * (radius ** 4)) * xr)))

    return result

def polar_isco_equation(bh_mass, a_star, radius) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    and radial distance,
    then calculates and returns the polar ISCO equation.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        radius (float): The radial distance from the black hole's center in meters.

    Returns:
        float: The calculated value of the polar ISCO equation.
    """
    a = a_star * gravitational_radius(bh_mass)
    m = gravitational_radius(bh_mass)

    #P(r)
    result = ((radius ** 3) * (((radius ** 2) * (radius - (6 * m))) + ((a ** 2) * ((3 * radius) + (4 * m))))) + ((a ** 4) * (((3 * radius) * (radius - (2 * m))) + (a ** 2)))

    return result
    
#black hole main structure
def gravitational_radius(bh_mass) -> float:
    """
    Receives the black hole's mass,
    then calculates and returns its gravitational radius.

    Args:
        bh_mass (int): The black hole's mass in kilograms.

    Returns:
        float: The calculated gravitational radius in meters.
    """
    global gravitational_radius_saved
    gravitational_radius = (bh_mass * gravitational_constant) / c2
    if gravitational_radius_saved == False:
        statistics("Gravitational Radius", length_unit_manager(gravitational_radius))
        gravitational_radius_saved = True
    return gravitational_radius

def singularity_radius(bh_mass, a_star, show) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    and display option,
    then calculates and returns the singularity radius.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        show (bool): Determines whether the singularity information
                     is displayed and saved in statistics.

    Returns:
        float: The calculated singularity radius in meters.
    """
    match a_star:
        case 0:
            singularity_radius = 0
            if show == True:
                print(Fore.LIGHTYELLOW_EX + f"Point Singularity at the Very Center with no Radius! {Fore.RESET}", end="\n")
                print(Fore.RED + "----------------------------------------" + Fore.RESET)
                statistics("Point Singularity Radius", 0)  
        case _:
            singularity_radius = a_star * gravitational_radius(bh_mass)
            if show == True:
                print(Fore.LIGHTYELLOW_EX + f"Ring Singularity Boyer-Lindquist Radius: {Fore.RESET} 0!", end="\n")
                print("         ********************            ")
                statistics("Ring Singularity Boyer-Lindquist Radius", 0)

                print(Fore.LIGHTYELLOW_EX + f"Ring Singularity Cartesian Radius: {Fore.RESET} {length_unit_manager(singularity_radius)} \n {Fore.LIGHTYELLOW_EX} Diameter: {Fore.RESET} {length_unit_manager(singularity_radius * 2)}!" + Fore.RESET)  
                print(Fore.RED + "----------------------------------------" + Fore.RESET) 
                statistics("Ring Singularity Cartesian Radius", length_unit_manager(singularity_radius))
                statistics("Ring Singularity Cartesian Diameter", length_unit_manager(singularity_radius * 2))
    return singularity_radius

def singularity_draw(bh_mass, a_star, singularity_radius, outer_event_horizon_radius) -> None:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    singularity radius, and outer event horizon radius,
    then draws the black hole's point or ring singularity.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        singularity_radius (float): The singularity radius in meters.
        outer_event_horizon_radius (float): The outer event horizon radius in meters.

    Returns:
        None: This function does not return a value.
    """
    match a_star:
        case 0:
            #from north pole to south pole of the singularity
            theta = np.linspace(0, np.pi, 100)

            #a turn around the point singularity
            phi = np.linspace(0, 2 * np.pi, 100)

            #create dots
            theta, phi = np.meshgrid(theta, phi) 

            #calling cartesian function to convert point singularity coordinates from boyer lindquist to cartesian
            x, y, z = cartesian(bh_mass, outer_event_horizon_radius / 70, theta, phi, a_star)

            text = "The Point Singularity Radius:"

            #creatig the black hole's point singularity
            ax.plot_surface(x, y, z, color="yellow", alpha=0.7)

            #drawing the arrow for poit singularity
            ax.plot([0, 0], [0, -outer_event_horizon_radius * 1.3], [0, 0], color="yellow")

            #adding the text for poit singularity
            ax.text(0, -outer_event_horizon_radius * 1.3, 0, f"{text} " f"{length_unit_manager(singularity_radius)}", color="yellow", path_effects=[pe.withStroke(linewidth=2, foreground="black")], fontsize=10)

            #setting base for the coordinates of the equatorial informations
            limit = outer_event_horizon_radius / 70

            ax.set_xlim(-limit * 100, limit * 100)
            ax.set_ylim(-limit * 100, limit * 100)
            ax.set_zlim(-limit * 100, limit * 100)
        case _:
            # The ring singularity lies in the equatorial plane
            theta = np.pi / 2       

            #a turn around the ring singularity
            phi = np.linspace(0, 2 * np.pi, 100)

            #create the mesh of dots for the surface
            theta, phi = np.meshgrid(theta, phi) 

            #calling ring_singularity_cartesian function to convert ring singularity coordinates from boyer lindquist to cartesian
            x, y, z = cartesian(bh_mass, 0, theta, phi, a_star)

            text = "The Ring Singularity Cartesian Radius:"

            #creatig the black hole's ring singularity
            ax.plot(x, y, z, color="yellow", linewidth=5)

            angle = np.radians(210)

            x = singularity_radius * np.sin(angle)
            y = singularity_radius * np.cos(angle)
            z = 0   

            #drawing the arrow for ring singularity
            ax.plot([x, x + outer_event_horizon_radius * 1.8 * np.sin(angle)], [y, y + outer_event_horizon_radius * 1.8 * np.cos(angle)], [z, z], color="yellow")

            #adding the text for ring singularity
            ax.text(x + outer_event_horizon_radius * 1.8 * np.sin(angle), y + outer_event_horizon_radius * 1.8 * np.cos(angle), z, f"{text} " f"{length_unit_manager(singularity_radius)}", color="yellow", path_effects=[pe.withStroke(linewidth=2, foreground="black")], fontsize=10)

            limit = singularity_radius * 1.5

            ax.set_xlim(-limit * 4, limit * 4)
            ax.set_ylim(-limit * 4, limit * 4)
            ax.set_zlim(-limit * 4, limit * 4)

    ax.set_box_aspect([1, 1, 1])

    #show the drawings
    plt.pause(0.5)

def inner_ergosphere_radius(bh_mass, a_star, theta, show) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    polar angle, and display option,
    then calculates and returns the inner ergosphere Boyer-Lindquist radius.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        theta (float): The polar angle in radians.
        show (bool): Determines whether the inner ergosphere's
                     Boyer-Lindquist and Cartesian radii and diameters
                     are displayed and saved in statistics.

    Returns:
        float: The calculated inner ergosphere Boyer-Lindquist radius in meters.
    """
    inner_ergosphere_radius = gravitational_radius(bh_mass) * (1 - np.sqrt(1 - ((a_star ** 2) * (np.cos(theta) ** 2))))
    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Inner Ergosphere Boyer-Linquist Radius: {Fore.RESET} {length_unit_manager(inner_ergosphere_radius)}", end="\n")
        statistics("Inner Ergosphere Boyer-Linquist Radius", length_unit_manager(inner_ergosphere_radius))
        print(Fore.LIGHTGREEN_EX + f"Inner Ergosphere Boyer-Linquist Diameter: {Fore.RESET} {length_unit_manager(inner_ergosphere_radius * 2)}", end="\n")
        statistics("Inner Ergosphere Boyer-Linquist Diameter", length_unit_manager(inner_ergosphere_radius * 2))
        print("         ********************            ")
        print(Fore.LIGHTCYAN_EX + f"Inner Ergosphere Cartesian Radius: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, inner_ergosphere_radius, a_star, theta))}", end="\n")
        statistics("Inner Ergosphere Cartesian Radius", length_unit_manager(cartesian_radius(bh_mass, inner_ergosphere_radius, a_star, theta)))
        print(Fore.LIGHTCYAN_EX + f"Inner Ergosphere Cartesian Diameter: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, inner_ergosphere_radius, a_star, theta) * 2)}", end="\n")
        statistics("Inner Ergosphere Cartesian Diameter", length_unit_manager(cartesian_radius(bh_mass, inner_ergosphere_radius, a_star, theta) * 2))
        print(Fore.RED + "----------------------------------------" + Fore.RESET) 
    return inner_ergosphere_radius

def inner_ergosphere_draw(bh_mass, a_star) -> None:
    """
    Receives the black hole's mass and dimensionless spin parameter,
    then draws the inner ergosphere in cartesian coordinates,
    including its Cartesian polar and equatorial radii.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.

    Returns:
        None: This function does not return a value.
    """
    if a_star != 0:
        #from north pole to south pole of the inner ergosphere
        theta = np.linspace(0, np.pi, 100)

        #a turn around the inner ergosphere
        phi = np.linspace(0, 2 * np.pi, 100)

        #create dots
        theta, phi = np.meshgrid(theta, phi)

        #creating an array of radius based on each theta
        r = inner_ergosphere_radius(bh_mass, a_star, theta, False)

        x, y, z = cartesian(bh_mass, r, theta, phi, a_star)

        ax.plot_surface(x, y, z, color="#460000", alpha=0.2, linewidth=3)

        #setting base for the coordinates of the polar informations
        polar_limit = inner_ergosphere_radius(bh_mass, a_star, np.radians(0), False)

        #setting base for the coordinates of the equatorial informations
        equatorial_limit = cartesian_radius(bh_mass, inner_ergosphere_radius(bh_mass, a_star, np.radians(90), False), a_star, np.radians(90))

        angle = np.radians(270)

        #setting coordinates for text and arrow for inner ergosphere cartesian polar radius
        x = polar_limit * np.sin(angle)
        y = polar_limit * np.cos(angle)
        z = polar_limit

        #drawing an arrow for inner ergosphere cartesian polar radius
        ax.plot([0, polar_limit], [0, 0], [z, z * 3], color="#460000")

        #adding an text for inner ergosphere cartesian polar radius
        ax.text(polar_limit, 0, z * 3, f"Inner Ergosphere Cartesian Polar Radius: " f"{length_unit_manager(polar_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="#460000",fontweight="bold", fontsize=10)


        #setting coordinates for text and arrow for inner ergosphere cartesian equatorial radius
        x = equatorial_limit * np.sin(angle)
        y = equatorial_limit * np.cos(angle)
        z = 0

        #drawing an arrow for inner ergosphere cartesian equatorial radius
        ax.plot([x, x * 3], [y, y * 3], [z, z], color="#460000")

        #adding the text for inner ergosphere cartesian equatorial radius
        ax.text(x * 3, y * 3, z, f"Inner Ergosphere Cartesian Equatorial Radius: " f"{length_unit_manager(equatorial_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="#460000",fontweight="bold", fontsize=10)


        ax.set_xlim(-equatorial_limit * 1.2, equatorial_limit * 1.2)
        ax.set_ylim(-equatorial_limit * 1.2, equatorial_limit * 1.2)
        ax.set_zlim(-equatorial_limit * 1.2, equatorial_limit * 1.2)

        ax.set_box_aspect([1, 1, 1])

        #show the drawings
        plt.pause(0.5)

def inner_event_horizon_radius(bh_type, bh_mass, a_star, theta, show) -> float | None:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    polar angle, and display option,
    then calculates and returns the inner event horizon Boyer-Lindquist radius.

    Args:
        bh_type (str): The black hole's type ('kerr' or '2').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        theta (float): The polar angle in radians.
        show (bool): Determines whether the inner event horizon's
                     Boyer-Lindquist and Cartesian radii and diameters
                     are displayed and saved in statistics.

    Returns:
        float | None: The calculated inner event horizon Boyer-Lindquist
                      radius in meters. Returns None if the black hole
                      type is not supported.
    """
    if bh_type == "kerr" or bh_type == "2":
        inner_radius = gravitational_radius(bh_mass) * (1 - np.sqrt(1 - pow(a_star,2)))
        if show == True:
            print(Fore.LIGHTGREEN_EX + f"Inner Event Horizon Boyer-Lindquist Radius: {Fore.RESET} {length_unit_manager(inner_radius)}", end="\n")
            statistics("Inner Event Horizon Boyer-Lindquist Radius", length_unit_manager(inner_radius))
            print(Fore.LIGHTGREEN_EX + f"Inner Event Horizon Boyer-Lindquist Diameter: {Fore.RESET} {length_unit_manager(inner_radius * 2)}", end="\n")
            statistics("Inner Event Horizon Boyer-Lindquist Diameter", length_unit_manager(inner_radius * 2))
            print("         ********************            ")
            print(Fore.LIGHTCYAN_EX + f"Inner Event Horizon Cartesian Radius: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, inner_radius, a_star, theta))}", end="\n")
            statistics("Inner Event Horizon Cartesian Radius", length_unit_manager(cartesian_radius(bh_mass, inner_radius, a_star, theta)))
            print(Fore.LIGHTCYAN_EX + f"Inner Event Horizon Cartesian Diameter: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, inner_radius, a_star, theta) * 2)}", end="\n")
            statistics("Inner Event Horizon Cartesian Diameter", length_unit_manager(cartesian_radius(bh_mass, inner_radius, a_star, theta) * 2))
            print(Fore.RED + "----------------------------------------" + Fore.RESET)  

        return inner_radius

def inner_event_horizon_draw(bh_type, bh_mass, a_star, inner_horizon_radius) -> None:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    and inner event horizon radius,
    then draws the inner event horizon in cartesian coordinates..

    Args:
        bh_type (str): The black hole's type ('kerr' or '2').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        inner_horizon_radius (float): The inner event horizon radius in meters.

    Returns:
        None: This function does not return a value.
    """
    #from north pole to south pole of the inner horizon
    theta = np.linspace(0, np.pi, 100)

    #a turn around the inner horizon
    phi = np.linspace(0, 2 * np.pi, 100)

    #create dots
    theta, phi = np.meshgrid(theta, phi)   

    #calling cartesian function to convert inner horizon coordinates from boyer-lindquist to cartesian
    x, y, z = cartesian(bh_mass, inner_horizon_radius, theta, phi, a_star)

    #creatig the black hole's inner event horizon
    ax.plot_surface(x, y, z, color="black", alpha=0.4)

    #setting base for the coordinates of the polar informations
    polar_limit = inner_event_horizon_radius(bh_type, bh_mass, a_star, np.radians(0), False)

    #setting base for the coordinates of the equatorial informations
    equatorial_limit = cartesian_radius(bh_mass, inner_horizon_radius, a_star, np.radians(90))

    angle = np.radians(55)

    #setting coordinates for text and arrow for inner horizon cartesian polar radius
    x = polar_limit * np.tan(angle)
    z = polar_limit * np.cos(angle)

    #drawing an arrow for inner ergosphere cartesian polar radius
    ax.plot([0, x], [0, 0], [polar_limit, z * 4], color="black")

    #adding an text for inner ergosphere cartesian polar radius
    ax.text(x, 0, z * 4, f"Inner Event Horizon Cartesian Polar Radius: " f"{length_unit_manager(polar_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="black", fontweight="bold", fontsize=10)

    #setting coordinates for text and arrow for inner horizon cartesian equatorial radius
    x = equatorial_limit * np.sin(angle)
    y = equatorial_limit * np.cos(angle)
    z = 0

    #drawing an arrow for inner horizon cartesian equatorial radius
    ax.plot([x, x * 1.7], [y, y * 1.7], [z ,z], color="black")

    #adding the text for inner horizon cartesian equatorial radius
    ax.text(x * 1.7, y * 1.7, z, f"Inner Event Horizon Cartesian Equatorial Radius: " f"{length_unit_manager(cartesian_radius(bh_mass, inner_horizon_radius, a_star, np.radians(90)))}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="black", fontweight="bold", fontsize=10)

    ax.set_xlim(-1 * equatorial_limit * 3, equatorial_limit * 3)
    ax.set_ylim(-1 * equatorial_limit * 3, equatorial_limit * 3)
    ax.set_zlim(-1 * equatorial_limit * 3, equatorial_limit * 3)

    ax.set_box_aspect([1, 1, 1])

    #show the drawings
    plt.pause(0.5)
    
def outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, show) -> float:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    polar angle, and display option,
    then calculates and returns the outer event horizon Boyer-Lindquist radius.

    Args:
        bh_type (str): The black hole's type ('schwarzschild' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        theta (float): The polar angle in radians.
        show (bool): Determines whether the outer event horizon's
                     Boyer-Lindquist and Cartesian radii and diameters
                     are displayed and saved in statistics.

    Returns:
        float: The calculated outer event horizon Boyer-Lindquist radius in meters.
    """
    match bh_type:
        case "schw" | "1":
            outer_radius = ((2 * bh_mass * gravitational_constant) / c2)
            if show == True:
                print(Fore.LIGHTGREEN_EX + f"Event Horizon Radius: {Fore.RESET} {length_unit_manager(outer_radius)}", end="\n")
                statistics("Event Horizon Radius", length_unit_manager(outer_radius))
                print(Fore.LIGHTGREEN_EX + f"Event Horizon Diameter: {Fore.RESET} {length_unit_manager(outer_radius * 2)}", end="\n")
                statistics("Event Horizon Diameter", length_unit_manager(outer_radius * 2))  
                print(Fore.RED + "----------------------------------------" + Fore.RESET)

        case "kerr" | "2":  
            outer_radius = gravitational_radius(bh_mass) * (1 + np.sqrt(1 - (a_star**2)))
            if show == True:
                print(Fore.LIGHTGREEN_EX + f"Outer Event Horizon Boyer-Lindquist Radius: {Fore.RESET} {length_unit_manager(outer_radius)}", end="\n")
                statistics("Outer Event Horizon Boyer-Lindquist Radius", length_unit_manager(outer_radius))
                print(Fore.LIGHTGREEN_EX + f"Outer Event Horizon Boyer-Lindquist Diameter: {Fore.RESET} {length_unit_manager(outer_radius * 2)}", end="\n")
                statistics("Outer Event Horizon Boyer-Lindquist Diameter", length_unit_manager(outer_radius * 2))
                print("         ********************            ")
                print(Fore.LIGHTCYAN_EX + f"Outer Event Horizon Cartesian Radius: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, outer_radius, a_star, theta))}", end="\n")
                statistics("Outer Event Horizon Cartesian Radius", length_unit_manager(cartesian_radius(bh_mass, outer_radius, a_star, theta)))
                print(Fore.LIGHTCYAN_EX + f"Outer Event Horizon Cartesian Diameter: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, outer_radius, a_star, theta) * 2)}", end="\n")
                statistics("Outer Event Horizon Cartesian Diameter", length_unit_manager(cartesian_radius(bh_mass, outer_radius, a_star, theta) * 2))
                print(Fore.RED + "----------------------------------------" + Fore.RESET)

    return outer_radius
    
def outer_event_horizon_draw(bh_mass, bh_type, a_star, outer_horizon_radius) -> None:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    and outer event horizon radius,
    then draws the outer event horizon in cartesian coordinates.

    Args:
        bh_type (str): The black hole's type ('kerr' or '2').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        outer_horizon_radius (float): The outer event horizon radius in meters.

    Returns:
        None: This function does not return a value.
    """
    #from north pole to south pole of the outer horizon
    theta = np.linspace(0, np.pi, 100)

    #a turn around the outer horizon
    phi = np.linspace(0, 2 * np.pi, 100)

    #create dots
    theta, phi = np.meshgrid(theta, phi)   

    #calling cartesian function to convert outer horizon coordinates from boyer-lindquist to cartesian
    x, y, z = cartesian(bh_mass, outer_horizon_radius, theta, phi, a_star)

    angle = np.radians(35)

    if bh_type == "schw" or bh_type == "1":
        #creatig the black hole's outer event horizon
        ax.plot_surface(x, y, z, color="black", alpha=0.7)

        #setting base for the coordinates of the equatorial informations
        equatorial_limit = outer_horizon_radius * 1.2

        #setting coordinates for text and arrow for outer horizon radius
        x = outer_horizon_radius * np.sin(angle)
        y = outer_horizon_radius * np.cos(angle)
        z = 0

        #drawing an arrow for the horizon radius
        ax.plot([x, x * 1.5], [y, y * 1.5], [z, z], color="darkgray")

        #adding the text for the horizon radius
        ax.text(x * 1.5, y * 1.5, z, f"Event Horizon Radius: " f"{length_unit_manager(outer_horizon_radius)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="black", fontweight="bold", fontsize=10)

    elif bh_type == "kerr" or bh_type == "2":
        #creatig the black hole's outer event horizon
        ax.plot_surface(x, y, z, color="black", alpha=0.5)

        #setting base for the coordinates of the polar informations
        polar_limit = outer_horizon_radius

        #setting base for the coordinates of the equatorial informations
        equatorial_limit = cartesian_radius(bh_mass, outer_horizon_radius, a_star, np.radians(90))

        #setting coordinates for text and arrow for outer horizon cartesian polar radius
        x = polar_limit * np.tan(angle)
        z = polar_limit * np.cos(angle)

        #drawing an arrow for inner ergosphere cartesian polar radius
        ax.plot([0, -x], [0, 0], [polar_limit, z * 1.7], color="black")

        #adding an text for inner ergosphere cartesian polar radius
        ax.text(-x, 0, z * 1.7, f"Outer Event Horizon Cartesian Polar Radius: " f"{length_unit_manager(polar_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="black", fontweight="bold", fontsize=10)

        #setting coordinates for text and arrow for outer horizon cartesian equatorial radius
        x = equatorial_limit * np.sin(angle)
        y = equatorial_limit * np.cos(angle)
        z = 0   

        #drawing an arrow for outer horizon cartesian equatorial radius
        ax.plot([x, x * 1.4], [y, y * 1.4], [z, z], color="black")

        #adding the text for outer horizon cartesian equatorial radius
        ax.text(x * 1.4, y * 1.4, z, f"Outer Event Horizon Cartesian Equatorial Radius: " f"{length_unit_manager(cartesian_radius(bh_mass, outer_horizon_radius, a_star, np.radians(90)))}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="black", fontweight="bold", fontsize=10)

    ax.set_xlim(-1 * equatorial_limit * 1.2, equatorial_limit * 1.2)
    ax.set_ylim(-1 * equatorial_limit * 1.2, equatorial_limit * 1.2)
    ax.set_zlim(-1 * equatorial_limit * 1.2, equatorial_limit * 1.2)

    ax.set_box_aspect([1, 1, 1])

    #show the drawings
    plt.pause(0.5)

def outer_ergosphere_radius(bh_mass, a_star, theta, show) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    polar angle, and display option,
    then calculates and returns the outer ergosphere Boyer-Lindquist radius.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        theta (float): The polar angle in radians.
        show (bool): Determines whether the outer ergosphere's
                     Boyer-Lindquist and Cartesian radii and diameters
                     are displayed and saved in statistics.

    Returns:
        float: The calculated outer ergosphere Boyer-Lindquist radius in meters.
    """
    outer_ergosphere_radius = gravitational_radius(bh_mass) * (1 + np.sqrt(1 - a_star ** 2 * np.cos(theta) ** 2))
    outer_ergosphere_radius_from_horizon = cartesian_radius(bh_mass, outer_ergosphere_radius, a_star, theta) - cartesian_radius(bh_mass, outer_event_horizon_radius("kerr", bh_mass, a_star, theta, False), a_star, theta)
    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Outer Ergosphere Boyer-Lindquist Radius: {Fore.RESET} {length_unit_manager(outer_ergosphere_radius)}", end="\n")
        statistics("Outer Ergosphere Boyer-Lindquist Radius", length_unit_manager(outer_ergosphere_radius))
        print(Fore.LIGHTGREEN_EX + f"Outer Ergosphere Boyer-Lindquist Diamater: {Fore.RESET} {length_unit_manager(outer_ergosphere_radius * 2)}", end="\n")
        statistics("Outer Ergosphere Boyer-Lindquist Diameter", length_unit_manager(outer_ergosphere_radius * 2))
        print("         ********************            ")
        print(Fore.LIGHTCYAN_EX + f"Outer Ergosphere Cartesian Radius: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, outer_ergosphere_radius, a_star, theta))}", end="\n")
        statistics("Outer Ergosphere Cartesian Radius", length_unit_manager(cartesian_radius(bh_mass, outer_ergosphere_radius, a_star, theta)))
        print(Fore.LIGHTCYAN_EX + f"Outer Ergosphere Cartesian Diameter: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, outer_ergosphere_radius, a_star, theta) * 2)}", end="\n")
        statistics("Outer Ergosphere Cartesian Diameter", length_unit_manager(cartesian_radius(bh_mass, outer_ergosphere_radius, a_star, theta) * 2))
        print("         ********************            ")
        print(Fore.LIGHTRED_EX + f"Extended about: {Fore.RESET} {length_unit_manager(outer_ergosphere_radius_from_horizon)} {Fore.LIGHTRED_EX} from the Outer Event Horizon at the Equator.", end="\n")
        statistics("Extension From the Event Horizon at the Equator", length_unit_manager(outer_ergosphere_radius_from_horizon))
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    return outer_ergosphere_radius

def outer_ergosphere_draw(bh_type, bh_mass, a_star) -> None:
    """
    Receives the black hole's type, mass, and dimensionless spin parameter,
    then draws the outer ergosphere in Cartesian coordinates,
    including its Cartesian polar and equatorial radii.

    Args:
        bh_type (str): The black hole's type ('kerr' or '2').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.

    Returns:
        None: This function does not return a value.
    """
    if bh_type == "kerr" or bh_type == "2":
        #from north pole to south pole of the outer ergosphere
        theta = np.linspace(0, np.pi, 100)

        #a turn around the outer ergosphere
        phi = np.linspace(0, 2 * np.pi, 100)

        #create dots
        theta, phi = np.meshgrid(theta, phi)

        #creating an array of radius based on each theta
        r = outer_ergosphere_radius(bh_mass, a_star, theta, False)

        #calling cartesian function to convert outer ergosphere coordinates from boyer-lindquist to cartesian
        x, y, z = cartesian(bh_mass, r, theta, phi, a_star)

        #creatig the black hole's outer ergosphere
        ax.plot_surface(x, y, z, color="deepskyblue", edgecolor="#2572A1", alpha=0.1, linewidth=0.1)

        #setting base for the coordinates of the polar informations
        polar_limit = outer_ergosphere_radius(bh_mass, a_star, np.radians(0), False)

        #setting base for the coordinates of the equatorial informations
        equatorial_limit = cartesian_radius(bh_mass, outer_ergosphere_radius(bh_mass, a_star, np.radians(90), False), a_star, np.radians(90))

        angle = np.radians(200)

        #setting coordinates for text and arrow for inner ergosphere cartesian equatorial radius
        y = polar_limit * np.cos(angle)
        z = polar_limit

        #drawing an arrow for outer ergosphere cartesian polar radius
        ax.plot([0, 0], [0, y], [z, z * 1.7], color="deepskyblue")

        #adding the text for outer ergosphere cartesian polar radius
        ax.text(0, y, z * 1.7, f"Outer Ergosphere Cartesian Polar Radius: " f"{length_unit_manager(polar_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="deepskyblue", fontweight="bold", fontsize=10)


        angle = np.radians(180)

        #setting coordinates for text and arrow for inner ergosphere cartesian equatorial radius
        x = equatorial_limit * np.sin(angle)
        y = equatorial_limit * np.cos(angle)
        z = 0

        #drawing an arrow for outer ergosphere cartesian equatorial radius
        ax.plot([x, x * 1.5], [y, y * 1.5], [z, z], color="deepskyblue")

        #adding the text for outer ergosphere cartesian equatorial radius
        ax.text(x, y * 1.5, z, f"Outer Ergosphere Cartesian Equatorial Radius: " f"{length_unit_manager(equatorial_limit)}", path_effects=[pe.withStroke(linewidth=2, foreground="white")], color="deepskyblue", fontweight="bold", fontsize=10)

        ax.set_xlim(-equatorial_limit * 1.2, equatorial_limit * 1.2)
        ax.set_ylim(-equatorial_limit * 1.2, equatorial_limit * 1.2)
        ax.set_zlim(-equatorial_limit * 1.2, equatorial_limit * 1.2)

        ax.set_box_aspect([1, 1, 1])

        #show the drawings
        plt.pause(0.5)

#space-time structures
def space_time_draw(dimension, event_horizon_radius) -> tuple[np.ndarray, np.ndarray, np.ndarray, list, Poly3DCollection | list[Poly3DCollection]]:
    """
    Receives the dimension and event horizon radius,
    then draws the space-time grid in Cartesian coordinates
    and returns its coordinate arrays, grid lines, and surfaces.

    Args:
        dimension (int): The dimension of the space-time grid (2D or 3D).
        event_horizon_radius (float): The event horizon radius in meters.

    Returns:
        tuple: Contains the Cartesian coordinate arrays, grid lines, and surfaces:
               x (np.ndarray): The X coordinates.
               y (np.ndarray): The Y coordinates.
               z (np.ndarray): The Z coordinates.
               flat_lines (list): The space-time grid lines.
               surfaces (Poly3DCollection | list[Poly3DCollection]):
                   The space-time grid surface in 2D or a list of surfaces in 3D.
    """
    #setting limits 
    limit = event_horizon_radius * 6

    flat_lines = []
    surfaces = []

    match dimension:
        case "2D":
            #setting limits
            x = np.linspace(-limit, limit, 40)
            y = np.linspace(-limit, limit, 40)
            #meshing dots
            x, y = np.meshgrid(x, y)

            z = np.zeros_like(x) - event_horizon_radius * 1.6

            #draw x lines
            for row in range(x.shape[0]):
                line, = ax.plot(x[row, :], y[row, :], z[row, :], color="white", linewidth=2, alpha=0.8)

                #saving x lines in the flat_lines
                flat_lines.append(line)

            #draw y lines
            for col in range(x.shape[1]):
                line, = ax.plot(x[:, col], y[:, col], z[:, col], color="white", linewidth=2, alpha=0.8)

                #saving y lines in the flat_lines
                flat_lines.append(line)

            #drawing and saving the surface
            surfaces = ax.plot_surface(x, y, z, color="#192841", linewidth=0, alpha=0.5)
        case "3D":
            line_alpha = 0.1
            line_color = "#505050"

            surface_alpha = 0.01
            surface_facecolor = "#586B8B"

            #setting limits
            x = np.linspace(-limit, limit, 15)
            y = np.linspace(-limit, limit, 15)
            z = np.linspace(-limit, limit, 15)

            #meshing dots
            x, y, z = np.meshgrid(x, y, z)

            #x
            x_lines = []
            x_surfaces = []

            #x lines
            for row_i in range(x.shape[1]):
                for row_j in range(x.shape[2]):
                    line = list(zip(x[:, row_i, row_j], y[:, row_i, row_j], z[:, row_i, row_j]))

                    #saving lines in the x_lines
                    x_lines.append(line)

                #x surfaces
                surface = [
                    (
                        x[row_i, 0, 0],
                        y[row_i, 0, 0],
                        z[row_i, 0, 0]
                    ),
                    (
                        x[row_i, -1, 0],
                        y[row_i, -1, 0],
                        z[row_i, -1, 0]
                    ),
                    (
                        x[row_i, -1, -1],
                        y[row_i, -1, -1],
                        z[row_i, -1, -1]
                    ),
                    (
                        x[row_i, 0, -1],
                        y[row_i, 0, -1],
                        z[row_i, 0, -1]
                    )
                ]

                #saving surfaces in the x_surfaces
                x_surfaces.append(surface)

            #all x lines becomes as one collection
            x_collection = Line3DCollection(x_lines, color=line_color, linewidth=1, alpha=line_alpha)

            #plot x lines
            ax.add_collection3d(x_collection)

            #saving x_collection in the flat_lines
            flat_lines.append(x_collection)

                
            #all x surfaces becomes as one collection
            x_surface_collection = Poly3DCollection(x_surfaces, facecolor=surface_facecolor, alpha=surface_alpha)

            #plot x surfaces
            ax.add_collection3d(x_surface_collection)

            #saving x_surface_collection in the surfaces
            surfaces.append(x_surface_collection)




            #y
            y_lines = []
            y_surfaces = []

            #y_lines
            for col_i in range(y.shape[1]):
                for col_j in range(y.shape[2]):
                    line = list(zip(x[col_i, :, col_j], y[col_i, :, col_j], z[col_i, :, col_j]))

                    #saving lines in the y_lines
                    y_lines.append(line)

                #y surfaces
                surface = [
                    (
                        x[0, col_i, 0],
                        y[0, col_i, 0],
                        z[0, col_i, 0]
                    ),
                    (
                        x[-1, col_i, 0],
                        y[-1, col_i, 0],
                        z[-1, col_i, 0]
                    ),
                    (
                        x[-1, col_i, -1],
                        y[-1, col_i, -1],
                        z[-1, col_i, -1]
                    ),
                    (
                        x[0, col_i, -1],
                        y[0, col_i, -1],
                        z[0, col_i, -1]
                    )
                ]
                
                #saving surfaces in the y_surfaces
                y_surfaces.append(surface)

            #all y lines becomes as one collection
            y_collection = Line3DCollection(y_lines, color=line_color, linewidth=1, alpha=line_alpha)

            #plot y lines
            ax.add_collection3d(y_collection)

            #saving x_collection in the flat_lines
            flat_lines.append(y_collection)

                
            #all y surfaces becomes as one collection
            y_surface_collection = Poly3DCollection(y_surfaces, facecolor=surface_facecolor, alpha=surface_alpha)

            #plot y surfaces
            ax.add_collection3d(y_surface_collection)

            #saving y_surface_collection in the surfaces
            surfaces.append(y_surface_collection)




            #z
            z_lines = []
            z_surfaces = []

            #z_lines
            for dep_i in range(z.shape[1]):
                for dep_j in range(z.shape[2]):
                    line = list(zip(x[dep_i, dep_j, :], y[dep_i, dep_j, :], z[dep_i, dep_j, :]))

                    #saving lines in the z_lines
                    z_lines.append(line)

                #z_surfaces
                surface = [
                    (
                        x[0, 0, dep_i],
                        y[0, 0, dep_i],
                        z[0, 0, dep_i]
                    ),
                    (
                        x[0, -1, dep_i],
                        y[0, -1, dep_i],
                        z[0, -1, dep_i]
                    ),
                    (
                        x[-1, -1, dep_i],
                        y[-1, -1, dep_i],
                        z[-1, -1, dep_i]
                    ),
                    (
                        x[-1, 0, dep_i],
                        y[-1, 0, dep_i],
                        z[-1, 0, dep_i]
                    )
                ]

                #saving surfaces in the z_surfaces
                z_surfaces.append(surface)

            #all z lines becomes as one collection
            z_collection = Line3DCollection(z_lines, color=line_color, linewidth=1, alpha=line_alpha)

            #plot z lines
            ax.add_collection3d(z_collection)

            #saving z_collection in the flat_lines
            flat_lines.append(z_collection)


            #all z surfaces becomes as one collection
            z_surface_collection = Poly3DCollection(z_surfaces, facecolor=surface_facecolor, alpha=surface_alpha)

            #plot z surfaces
            ax.add_collection3d(z_surface_collection)

            #saving z_surface_collection in the surfaces
            surfaces.append(z_surface_collection)




            # #top
            # surface = ax.plot_surface(x[:, :, 0], y[:, :, 0], z[:, :, 0], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

            # #bottom
            # surface = ax.plot_surface(x[:, :, -1], y[:, :, -1], z[:, :, -1], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

            # #front
            # surface = ax.plot_surface(x[:, 0, :], y[:, 0, :], z[:, 0, :], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

            # #back
            # surface = ax.plot_surface(x[:, -1, :], y[:, -1, :], z[:, -1, :], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

            # #right
            # surface = ax.plot_surface(x[0, :, :], y[0, :, :], z[0, :, :], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

            # #left
            # surface = ax.plot_surface(x[-1, :, :], y[-1, :, :], z[-1, :, :], color="#192841", linewidth=0, alpha=0.5)
            # surfaces.append(surface)

    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)
    
    ax.set_box_aspect([1, 1, 1])

    #show the drawings
    plt.pause(0.5)

    return x, y, z, flat_lines, surfaces

def bend_space_time(x ,y, z, flat_lines, surfaces, dimension, event_horizon_radius) -> tuple[np.ndarray, np.ndarray, np.ndarray, list, Poly3DCollection | list[Poly3DCollection]]:
    """
    Receives the Cartesian coordinate arrays, grid lines, surfaces,
    dimension, and event horizon radius from the function 'space_time_draw()',
    then bends the space-time grid and draws the resulting structure
    in Cartesian coordinates.

    Args:
        x (np.ndarray): The X coordinates of the space-time grid.
        y (np.ndarray): The Y coordinates of the space-time grid.
        z (np.ndarray): The Z coordinates of the space-time grid.
        flat_lines (list): The existing space-time grid lines.
        surfaces (Poly3DCollection | list[Poly3DCollection]):
            The existing space-time grid surface in 2D
            or a list of surfaces in 3D.
        dimension (str): The dimension of the space-time grid ('2D' or '3D').
        event_horizon_radius (float): The event horizon radius in meters.

    Returns:
        tuple: Contains the updated Cartesian coordinate arrays, grid lines, and surfaces:
               x (np.ndarray): The updated X coordinates.
               y (np.ndarray): The updated Y coordinates.
               z (np.ndarray): The updated Z coordinates.
               flat_lines (list): The newly drawn space-time grid lines.
               surfaces (Poly3DCollection | list[Poly3DCollection]):
                   The newly drawn space-time grid surface in 2D
                   or a list of surfaces in 3D.
    """
    #removing flat_lines
    for line in flat_lines:
        line.remove()

    match dimension:
        case "2D":
            surfaces.remove()

            flat_lines = []
            surfaces = []

            #calculating the distance of each dot from the (0, 0)
            r = np.sqrt(x ** 2 + y ** 2)

            #main formula for setting z depends to the horizon's radius
            epsilon = event_horizon_radius * 0.001

            z = (event_horizon_radius * np.log(np.maximum(r - event_horizon_radius, epsilon) / event_horizon_radius)) - event_horizon_radius * 1.6

            #draw horizontal lines
            for row in range(x.shape[0]):
                line, = ax.plot(x[row, :], y[row, :], z[row, :], color="white", linewidth=2, alpha=0.8)

                #saving horizontal lines in the flat_lines
                flat_lines.append(line)

            #draw vertical lines
            for col in range(x.shape[1]):
                line, = ax.plot(x[:, col], y[:, col], z[:, col], color="white", linewidth=2, alpha=0.8)

                #saving vertical lines in the flat_lines
                flat_lines.append(line)    

            #drawing and saving the surface
            surface = ax.plot_surface(x, y, z, color="#192841", linewidth=0, alpha=0.2, shade=False)

            surfaces = surface  
            
        case "3D":
            line_alpha = 0.1
            surface_alpha = 0.01

            #removing surface
            for surface in surfaces:
                surface.remove()

            flat_lines = []
            surfaces = []

            #calculating the distance of each dot from the (0, 0, 0)
            r = np.sqrt(x ** 2 + y ** 2 + z ** 2)

            #checking if r equals zero (preventing zero division)
            r_safe = np.where(r > 0, r, 1)

            #main formula for calculating the bend factor
            epsilon = event_horizon_radius * 0.001

            bend_factor = (event_horizon_radius * np.log(np.maximum(r - event_horizon_radius, epsilon) / event_horizon_radius)) - event_horizon_radius * 1.6

            #calculating the new radial distance
            new_r = np.maximum(r + bend_factor, epsilon)

            #calculating the radial scale
            scale = new_r / r_safe

            #applying the bend factor to coordinates
            x = x * scale
            y = y * scale
            z = z * scale

            bend_color_strength = np.clip(np.abs(bend_factor) / (event_horizon_radius * 5), 0, 1) * 255

            #creating r1 and r2 empty array like 3D-shape of bend_color_strength
            r1 = np.empty(bend_color_strength.shape, dtype=str)
            r2 = np.empty(bend_color_strength.shape, dtype=str)
            line_colors = np.empty(bend_color_strength.shape, dtype=object)
            surface_facecolors = np.empty(bend_color_strength.shape, dtype=object)

            red_strength_quotient = bend_color_strength // 16

            red_strength_remainder = bend_color_strength % 16

            for i in range(bend_color_strength.shape[0]):
                for j in range(bend_color_strength.shape[1]):
                    for k in range(bend_color_strength.shape[2]):
                        r1[i][j][k] = color_hex_list[int(red_strength_quotient[i][j][k])][1]
                        r2[i][j][k] = color_hex_list[int(red_strength_remainder[i][j][k])][1]

                        line_colors[i][j][k] = "#" + (r1)[i][j][k] + (r2)[i][j][k] + "1010"
                        surface_facecolors[i][j][k] = "#" + (r1)[i][j][k] + (r2)[i][j][k] + "1010"
            
            #x
            x_lines = []
            x_lines_colors = []
            x_surfaces = []
            x_surfaces_colors = []

            #x lines
            for row_i in range(x.shape[1]):
                for row_j in range(x.shape[2]):
                    line = list(zip(x[:, row_i, row_j], y[:, row_i, row_j], z[:, row_i, row_j]))

                    #saving lines in the x_lines
                    x_lines.append(line)

                    #finding the closest point to the center and extracting it's color
                    x_lines_colors.append(line_colors[np.argmin(r[:, row_i, row_j])][row_i][row_j])

                #x surfaces
                surface = [
                    (
                        x[row_i, 0, 0],
                        y[row_i, 0, 0],
                        z[row_i, 0, 0]
                    ),
                    (
                        x[row_i, -1, 0],
                        y[row_i, -1, 0],
                        z[row_i, -1, 0]
                    ),
                    (
                        x[row_i, -1, -1],
                        y[row_i, -1, -1],
                        z[row_i, -1, -1]
                    ),
                    (
                        x[row_i, 0, -1],
                        y[row_i, 0, -1],
                        z[row_i, 0, -1]
                    )
                ]

                #saving surfaces in the x_surfaces
                x_surfaces.append(surface)

                #finding the closest point to the center and extracting it's color
                x_surfaces_colors.append(surface_facecolors[row_i, x.shape[1] // 2, x.shape[2] // 2])

            #all x lines becomes as one collection
            x_collection = Line3DCollection(x_lines, color=x_lines_colors, linewidth=0.5, alpha=line_alpha)

            #plot x lines
            ax.add_collection3d(x_collection)

            #saving x_collection in the flat_lines
            flat_lines.append(x_collection)

                
            #all x surfaces becomes as one collection
            x_surface_collection = Poly3DCollection(x_surfaces, facecolor=x_surfaces_colors, alpha=surface_alpha)

            #plot x surfaces
            ax.add_collection3d(x_surface_collection)

            #saving x_surface_collection in the surfaces
            surfaces.append(x_surface_collection)




            #y
            y_lines = []
            y_lines_colors = []
            y_surfaces = []
            y_surfaces_colors = []

            #y_lines
            for col_i in range(y.shape[1]):
                for col_j in range(y.shape[2]):
                    line = list(zip(x[col_i, :, col_j], y[col_i, :, col_j], z[col_i, :, col_j]))

                    #saving lines in the y_lines
                    y_lines.append(line)

                    #finding the closest point to the center and extracting it's color
                    y_lines_colors.append(line_colors[col_i][np.argmin(r[col_i, :, col_j])][col_j])

                #y surfaces
                surface = [
                    (
                        x[0, col_i, 0],
                        y[0, col_i, 0],
                        z[0, col_i, 0]
                    ),
                    (
                        x[-1, col_i, 0],
                        y[-1, col_i, 0],
                        z[-1, col_i, 0]
                    ),
                    (
                        x[-1, col_i, -1],
                        y[-1, col_i, -1],
                        z[-1, col_i, -1]
                    ),
                    (
                        x[0, col_i, -1],
                        y[0, col_i, -1],
                        z[0, col_i, -1]
                    )
                ]
                
                #saving surfaces in the y_surfaces
                y_surfaces.append(surface)

                #finding the closest point to the center and extracting it's color
                y_surfaces_colors.append(surface_facecolors[y.shape[0] // 2, col_i, y.shape[2] // 2])

            #all y lines becomes as one collection
            y_collection = Line3DCollection(y_lines, color=y_lines_colors, linewidth=0.5, alpha=line_alpha)

            #plot y lines
            ax.add_collection3d(y_collection)

            #saving x_collection in the flat_lines
            flat_lines.append(y_collection)

                
            #all y surfaces becomes as one collection
            y_surface_collection = Poly3DCollection(y_surfaces, facecolor=y_surfaces_colors, alpha=surface_alpha)

            #plot y surfaces
            ax.add_collection3d(y_surface_collection)

            #saving y_surface_collection in the surfaces
            surfaces.append(y_surface_collection)




            #z
            z_lines = []
            z_lines_colors = []
            z_surfaces = []
            z_surfaces_colors = []

            #z_lines
            for dep_i in range(z.shape[1]):
                for dep_j in range(z.shape[2]):
                    line = list(zip(x[dep_i, dep_j, :], y[dep_i, dep_j, :], z[dep_i, dep_j, :]))

                    #saving lines in the z_lines
                    z_lines.append(line)

                    z_lines_colors.append(line_colors[dep_i][dep_j][np.argmin(r[dep_i, dep_j, :])])

                #z_surfaces
                surface = [
                    (
                        x[0, 0, dep_i],
                        y[0, 0, dep_i],
                        z[0, 0, dep_i]
                    ),
                    (
                        x[0, -1, dep_i],
                        y[0, -1, dep_i],
                        z[0, -1, dep_i]
                    ),
                    (
                        x[-1, -1, dep_i],
                        y[-1, -1, dep_i],
                        z[-1, -1, dep_i]
                    ),
                    (
                        x[-1, 0, dep_i],
                        y[-1, 0, dep_i],
                        z[-1, 0, dep_i]
                    )
                ]

                #saving surfaces in the z_surfaces
                z_surfaces.append(surface)

                #finding the closest point to the center and extracting it's color
                z_surfaces_colors.append(surface_facecolors[z.shape[0] // 2, z.shape[1] // 2, dep_i])

            #all z lines becomes as one collection
            z_collection = Line3DCollection(z_lines, color=z_lines_colors, linewidth=0.5, alpha=line_alpha)

            #plot z lines
            ax.add_collection3d(z_collection)

            #saving z_collection in the flat_lines
            flat_lines.append(z_collection)


            #all z surfaces becomes as one collection
            z_surface_collection = Poly3DCollection(z_surfaces, facecolor=z_surfaces_colors, alpha=surface_alpha)

            #plot z surfaces
            ax.add_collection3d(z_surface_collection)

            #saving z_surface_collection in the surfaces
            surfaces.append(z_surface_collection)
                        
    #show the drawings
    plt.pause(0.5)

    return x, y, z, flat_lines, surfaces

def twist_space_time(bh_mass, a_star, x, y, z, flat_lines, surfaces, dimension, event_horizon_radius) -> tuple[np.ndarray, np.ndarray, np.ndarray, list, Poly3DCollection | list[Poly3DCollection]]:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    Cartesian coordinate arrays, grid lines, surfaces,
    dimension, and event horizon radius from the function 'bend_space_time()',
    then twists the space-time grid due to frame dragging
    and draws the resulting structure in Cartesian coordinates.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        x (np.ndarray): The X coordinates of the space-time grid.
        y (np.ndarray): The Y coordinates of the space-time grid.
        z (np.ndarray): The Z coordinates of the space-time grid.
        flat_lines (list): The existing space-time grid lines.
        surfaces (Poly3DCollection | list[Poly3DCollection]):
            The existing space-time grid surface in 2D
            or a list of surfaces in 3D.
        dimension (str): The dimension of the space-time grid ('2D' or '3D').
        event_horizon_radius (float): The event horizon radius in meters.

    Returns:
        tuple: Contains the updated Cartesian coordinate arrays, grid lines, and surfaces:
               x (np.ndarray): The updated X coordinates.
               y (np.ndarray): The updated Y coordinates.
               z (np.ndarray): The updated Z coordinates.
               flat_lines (list): The newly drawn space-time grid lines.
               surfaces (Poly3DCollection | list[Poly3DCollection]):
                   The newly drawn space-time grid surface in 2D
                   or a list of surfaces in 3D.
    """
    if a_star != 0:
        #removing flat_lines
        for line in flat_lines:
            line.remove()
        match dimension:
            case "2D":
                #removing surface
                surfaces.remove()

                flat_lines = []
                surface = []

                #creating an array of distances of every point in the space-time network
                r = np.sqrt((x ** 2) + (y ** 2))

                #calculating frame dragging angular velocity for each point and saving them into an array of omegas
                omega = frame_dragging_angular_velocity(bh_mass, a_star, r, np.pi / 2)

                #calculating twist strength for each omega
                twist_strength = omega * event_horizon_radius / c * 5

                x_twist = x * np.cos(twist_strength) - y * np.sin(twist_strength)
                y_twist = x * np.sin(twist_strength) + y * np.cos(twist_strength)
                z_twist = z

                #draw horizontal lines
                for row in range(x.shape[0]):
                    line, = ax.plot(x_twist[row, :], y_twist[row, :], z_twist[row, :], color="black", linewidth=1, alpha=0.2)

                    #saving horizontal lines in the flat_lines
                    flat_lines.append(line)

                #draw vertical lines
                for col in range(x.shape[1]):
                    line, = ax.plot(x_twist[:, col], y_twist[:, col], z_twist[:, col], color="black", linewidth=1, alpha=0.2)

                    #saving vertical lines in the flat_lines
                    flat_lines.append(line)    

                #drawing and saving the surface
                surface = ax.plot_surface(x_twist, y_twist, z_twist, color="#192841", linewidth=0, alpha=0.2)   
            case "3D":
                line_alpha = 0.1
                surface_alpha = 0.01

                #removing surface
                for surface in surfaces:
                    surface.remove()

                flat_lines = []
                surfaces = []

                #creating an array of distances of every point in the space-time network
                r = np.sqrt((x ** 2) + (y ** 2) + (z ** 2))

                #calculating frame dragging angular velocity for each point and saving them into an array of omegas
                omega = np.asarray(frame_dragging_angular_velocity(bh_mass, a_star, r, np.pi / 2)).copy()
                omega = np.where(r == 0, 0, omega)

                #calculating twist strength for each omega
                twist_strength = omega * event_horizon_radius / c * 5

                x_twist = x * np.cos(twist_strength) - y * np.sin(twist_strength)
                y_twist = x * np.sin(twist_strength) + y * np.cos(twist_strength)
                z_twist = z

                twist_color_strength = np.clip(np.abs(twist_strength) / 5, 0, 1) * 255

                #creating r1 and r2 empty array like 3D-shape of bend_color_strength
                r1 = np.empty(twist_color_strength.shape, dtype=str)
                r2 = np.empty(twist_color_strength.shape, dtype=str)
                line_colors = np.empty(twist_color_strength.shape, dtype=object)
                surface_facecolors = np.empty(twist_color_strength.shape, dtype=object)

                red_strength_quotient = twist_color_strength // 16

                red_strength_reminder = twist_color_strength % 16

                for i in range(twist_color_strength.shape[0]):
                    for j in range(twist_color_strength.shape[1]):
                        for k in range(twist_color_strength.shape[2]):
                            r1[i][j][k] = color_hex_list[int(red_strength_quotient[i][j][k])][1]
                            r2[i][j][k] = color_hex_list[int(red_strength_reminder[i][j][k])][1]

                            line_colors[i][j][k] = "#" + (r1)[i][j][k] + (r2)[i][j][k] + "1010"
                            surface_facecolors[i][j][k] = "#243A" + (r1)[i][j][k] + (r2)[i][j][k]
                #x
                x_lines = []
                x_lines_colors = []
                x_surfaces = []
                x_surfaces_colors = []

                #x lines
                for row_i in range(x.shape[1]):
                    for row_j in range(x.shape[2]):
                        line = list(zip(x_twist[:, row_i, row_j], y_twist[:, row_i, row_j], z_twist[:, row_i, row_j]))

                        #saving lines in the x_lines
                        x_lines.append(line)

                        #finding the closest point to the center and extracting it's color
                        x_lines_colors.append(line_colors[np.argmin(r[:, row_i, row_j])][row_i][row_j])

                    #x surfaces
                    surface = [
                        (
                            x_twist[row_i, 0, 0],
                            y_twist[row_i, 0, 0],
                            z_twist[row_i, 0, 0]
                        ),
                        (
                            x_twist[row_i, -1, 0],
                            y_twist[row_i, -1, 0],
                            z_twist[row_i, -1, 0]
                        ),
                        (
                            x_twist[row_i, -1, -1],
                            y_twist[row_i, -1, -1],
                            z_twist[row_i, -1, -1]
                        ),
                        (
                            x_twist[row_i, 0, -1],
                            y_twist[row_i, 0, -1],
                            z_twist[row_i, 0, -1]
                        )
                    ]

                    #saving surfaces in the x_surfaces
                    x_surfaces.append(surface)

                    #finding the closest point to the center and extracting it's color
                    x_surfaces_colors.append(surface_facecolors[row_i, x.shape[1] // 2, x.shape[2] // 2])

                #all x lines becomes as one collection
                x_collection = Line3DCollection(x_lines, color=x_lines_colors, linewidth=0.5, alpha=line_alpha)

                #plot x lines
                ax.add_collection3d(x_collection)

                #saving x_collection in the flat_lines
                flat_lines.append(x_collection)

                    
                #all x surfaces becomes as one collection
                x_surface_collection = Poly3DCollection(x_surfaces, facecolor=x_surfaces_colors, alpha=surface_alpha)

                #plot x surfaces
                ax.add_collection3d(x_surface_collection)

                #saving x_surface_collection in the surfaces
                surfaces.append(x_surface_collection)




                #y
                y_lines = []
                y_lines_colors = []
                y_surfaces = []
                y_surfaces_colors = []

                #y_lines
                for col_i in range(y.shape[1]):
                    for col_j in range(y.shape[2]):
                        line = list(zip(x_twist[col_i, :, col_j], y_twist[col_i, :, col_j], z_twist[col_i, :, col_j]))

                        #saving lines in the y_lines
                        y_lines.append(line)

                        #finding the closest point to the center and extracting it's color
                        y_lines_colors.append(line_colors[col_i][np.argmin(r[col_i, :, col_j])][col_j])

                    #y surfaces
                    surface = [
                        (
                            x_twist[0, col_i, 0],
                            y_twist[0, col_i, 0],
                            z_twist[0, col_i, 0]
                        ),
                        (
                            x_twist[-1, col_i, 0],
                            y_twist[-1, col_i, 0],
                            z_twist[-1, col_i, 0]
                        ),
                        (
                            x_twist[-1, col_i, -1],
                            y_twist[-1, col_i, -1],
                            z_twist[-1, col_i, -1]
                        ),
                        (
                            x_twist[0, col_i, -1],
                            y_twist[0, col_i, -1],
                            z_twist[0, col_i, -1]
                        )
                    ]
                    
                    #saving surfaces in the y_surfaces
                    y_surfaces.append(surface)

                    #finding the closest point to the center and extracting it's color
                    y_surfaces_colors.append(surface_facecolors[y.shape[0] // 2, col_i, y.shape[2] // 2])

                #all y lines becomes as one collection
                y_collection = Line3DCollection(y_lines, color=y_lines_colors, linewidth=0.5, alpha=line_alpha)

                #plot y lines
                ax.add_collection3d(y_collection)

                #saving x_collection in the flat_lines
                flat_lines.append(y_collection)

                    
                #all y surfaces becomes as one collection
                y_surface_collection = Poly3DCollection(y_surfaces, facecolor=y_surfaces_colors, alpha=surface_alpha)

                #plot y surfaces
                ax.add_collection3d(y_surface_collection)

                #saving y_surface_collection in the surfaces
                surfaces.append(y_surface_collection)




                #z
                z_lines = []
                z_lines_colors = []
                z_surfaces = []
                z_surfaces_colors = []

                #z_lines
                for dep_i in range(z.shape[1]):
                    for dep_j in range(z.shape[2]):
                        line = list(zip(x_twist[dep_i, dep_j, :], y_twist[dep_i, dep_j, :], z_twist[dep_i, dep_j, :]))

                        #saving lines in the z_lines
                        z_lines.append(line)

                        z_lines_colors.append(line_colors[dep_i][dep_j][np.argmin(r[dep_i, dep_j, :])])

                    #z_surfaces
                    surface = [
                        (
                            x_twist[0, 0, dep_i],
                            y_twist[0, 0, dep_i],
                            z_twist[0, 0, dep_i]
                        ),
                        (
                            x_twist[0, -1, dep_i],
                            y_twist[0, -1, dep_i],
                            z_twist[0, -1, dep_i]
                        ),
                        (
                            x_twist[-1, -1, dep_i],
                            y_twist[-1, -1, dep_i],
                            z_twist[-1, -1, dep_i]
                        ),
                        (
                            x_twist[-1, 0, dep_i],
                            y_twist[-1, 0, dep_i],
                            z_twist[-1, 0, dep_i]
                        )
                    ]

                    #saving surfaces in the z_surfaces
                    z_surfaces.append(surface)

                    #finding the closest point to the center and extracting it's color
                    z_surfaces_colors.append(surface_facecolors[z.shape[0] // 2, z.shape[2] // 2, dep_i])

                #all z lines becomes as one collection
                z_collection = Line3DCollection(z_lines, color=z_lines_colors, linewidth=0.5, alpha=line_alpha)

                #plot z lines
                ax.add_collection3d(z_collection)

                #saving z_collection in the flat_lines
                flat_lines.append(z_collection)


                #all z surfaces becomes as one collection
                z_surface_collection = Poly3DCollection(z_surfaces, facecolor=z_surfaces_colors, alpha=surface_alpha)

                #plot z surfaces
                ax.add_collection3d(z_surface_collection)

                #saving z_surface_collection in the surfaces
                surfaces.append(z_surface_collection)

    #show the drawings
    plt.pause(0.5)

    return x_twist, y_twist, z_twist, flat_lines, surfaces

#orbital structures

#photon orbitals
def photon_sphere_radius(bh_type, bh_mass, a_star, direction, theta, show) -> float:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    orbital direction, polar angle, and display option,
    then calculates and returns the photon sphere Boyer-Lindquist radius.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        theta (float): The polar angle in radians.
        show (bool): Determines whether the photon sphere's
                     Boyer-Lindquist and Cartesian radii,
                     frame-dragging linear speed,
                     and distance from the outer event horizon
                     are displayed and saved in statistics.

    Returns:
        float: The calculated photon sphere Boyer-Lindquist radius in meters.
    """
    if a_star == 0:
        phs_radius = 3 * gravitational_radius(bh_mass)
        if show == True:
            print(Fore.LIGHTGREEN_EX + f"Photon Sphere Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(phs_radius)}", end="\n")
            statistics(f"Photon Sphere Radius at {round(np.degrees(theta))}°", length_unit_manager(phs_radius))
    else:
        if a_star == 1 and direction == "prograde":
            a_star = 0.999999999999999

        m = gravitational_radius(bh_mass)

        roots = []

        #creating 4000 possible radiuses to check if it's the photon ring or not
        r_possible_values = np.linspace(np.nextafter(outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), np.inf), m * 4, 4000)

        tolerance = 1e-10

        f1 = photon_equation(bh_mass, a_star, r_possible_values[0], direction, theta)

        for r1, r2 in zip(r_possible_values[:-1], r_possible_values[1:]):

            f2 = photon_equation(bh_mass, a_star, r2, direction, theta)
        
            if not np.isfinite(f1) or not np.isfinite(f2):
                f1 = f2
                continue

            if abs(f1) < tolerance:
                root = r1
            elif abs(f2) < tolerance:
                root = r2
            elif f1 * f2 < 0:
                root = opt.brentq(
                    lambda r: photon_equation(bh_mass, a_star, r, direction, theta),
                    r1,
                    r2
                )

            else:
                f1 = f2
                continue

            if not roots or abs(root - roots[-1]) > tolerance:
                roots.append(root)

            f1 = f2

        match direction:
            case "prograde":
                phs_radius = min(roots)
                if show == True:
                    print(Fore.LIGHTGREEN_EX + f"Co-Rotating Photon Sphere Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(phs_radius)}", end="\n")
                    statistics(f"Co-Rotating Photon Sphere Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°", length_unit_manager(phs_radius))
                    print(Fore.LIGHTCYAN_EX + f"Co-Rotating Photon Sphere Max Cartesian Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta))}", end="\n")
                    statistics(f"Co-Rotating Photon Sphere Max Cartesian Radius at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta)))
            case "retrograde":
                phs_radius = max(roots)
                if show == True:
                    print(Fore.LIGHTGREEN_EX + f"Counter-Rotating Photon Sphere Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(phs_radius)}", end="\n")
                    statistics(f"Counter-Rotating Photon Sphere Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°", length_unit_manager(phs_radius))
                    print(Fore.LIGHTCYAN_EX + f"Counter-Rotating Photon Sphere Max Cartesian Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta))}", end="\n")
                    statistics(f"Counter-Rotating Photon Sphere Max Cartesian Radius at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta)))

        if show == True:
            fda_velocity = frame_dragging_angular_velocity(bh_mass, a_star, phs_radius, theta)
            fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, phs_radius, theta)
            if np.isclose(fdl_velocity, 0, atol=1e-6, rtol=0):
                fdl_velocity = 0.0
            print(Fore.RED + f"Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°: {Fore.RESET} {speed_unit_manager(fdl_velocity)}", end="\n")
            match direction:
                case "prograde":
                    statistics(f"Co-Rotating Photon Sphere Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°", speed_unit_manager(fdl_velocity))
                case "retrograde":
                    statistics(f"Counter-Rotating Photon Sphere Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°", speed_unit_manager(fdl_velocity))

    if show == True:
        print("         ********************            ") 
        print(Fore.LIGHTRED_EX + f"it's about: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), a_star, theta))} {Fore.LIGHTRED_EX} from the Outer Event Horizon.", end="\n")
        match direction:
            case "prograde":
                statistics(f"Co-Rotating Photon Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), a_star, theta)))
            case "retrograde":
                statistics(f"Counter-Rotating Photon Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), a_star, theta)))
            case _:
                statistics(f"Photon Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, phs_radius, a_star, theta) - cartesian_radius(bh_mass, outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), a_star, theta)))
        print(Fore.RED + "----------------------------------------" + Fore.RESET)
    return phs_radius

def photon_ring_draw(bh_type, bh_mass, a_star, direction, polar_angle, azimuthal_angle) -> None:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    orbital direction, polar angle, and azimuthal angle,
    then draws the photon ring in Cartesian coordinates.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde') for kerr black holes.
        polar_angle (float): The polar angle of the photon ring in radians.
        azimuthal_angle (float): The azimuthal angle of the photon ring in radians.

    Returns:
        None: This function does not return a value.
    """
    #setting the amount of the ring inclination
    inclination = np.pi / 2 - polar_angle
    
    #a turn around the ring
    phi = np.linspace(0, 2 * np.pi, 100)

    if bh_type == "schw" or bh_type == "1":
        #getting radius from photon sphere function
        r = photon_sphere_radius(bh_type, bh_mass, a_star, "", polar_angle, False)

        #converting angles and radii into coordinates
        x, y, z = cartesian(bh_mass, r, np.pi / 2, phi, a_star)

        #rotate the ring around x-axis
        y_rot = y * np.cos(inclination) - z * np.sin(inclination)
        z_rot = y * np.sin(inclination) + z * np.cos(inclination)

        y = y_rot
        z = z_rot

        #rotate the ring around z-axis
        x_rot = x * np.cos(azimuthal_angle - np.pi / 2) - y * np.sin(azimuthal_angle - np.pi / 2)
        y_rot = x * np.sin(azimuthal_angle - np.pi / 2) + y * np.cos(azimuthal_angle - np.pi / 2)

        x = x_rot
        y = y_rot

        text = "Photon Ring Radius at"

        #creatig the black hole's photon sphere
        ax.plot(x, y, z, color="red", linewidth=1)

        x_text = r * np.sin(polar_angle)
        y_text = r * np.cos(polar_angle)
        z_text = 0

        #rotate text position around x-axis
        y_rot = y_text * np.cos(inclination) - z_text * np.sin(inclination)
        z_rot = y_text * np.sin(inclination) + z_text * np.cos(inclination)

        y_text = y_rot
        z_text = z_rot

        #rotate text position around z-axis
        x_rot = x_text * np.cos(azimuthal_angle - np.pi / 2) - y_text * np.sin(azimuthal_angle - np.pi / 2)
        y_rot = x_text * np.sin(azimuthal_angle - np.pi / 2) + y_text * np.cos(azimuthal_angle - np.pi / 2)

        x_text = x_rot
        y_text = y_rot

        #drawing the arrow for photon sphere
        ax.plot([x_text, x_text * 1.3], [y_text, y_text * 1.3], [z_text, z_text], color="red", linewidth=1)

        #adding the text for photon sphere
        ax.text(x_text * 1.3, y_text * 1.3, z_text, f"{text} {round(np.degrees(polar_angle))}°: " f"{length_unit_manager(r)}", color="red", path_effects=[pe.withStroke(linewidth=2, foreground="white")], fontsize=10)
    elif bh_type == "kerr" or bh_type == "2":
        match direction:
            case "prograde":
                text = "Co-Rotating Photon Ring Max Cartesian Radius at"
                color = "red"
            case "retrograde":
                text = "Counter-Rotating Photon Ring Max Cartesian Radius at"
                color = "#ff7f3e"

        #getting radius from photon sphere function
        r = photon_sphere_radius(bh_type, bh_mass, a_star, direction, polar_angle, False)

        #creating the photon ring in Cartesian coordinates
        ring_radius = cartesian_radius(bh_mass, r, a_star, polar_angle)

        #cartesian radial direction for the specified polar and azimuthal angles
        x_center, y_center, z_center = cartesian(bh_mass, r, polar_angle, azimuthal_angle, a_star)

        radial_vector = np.array([x_center, y_center, z_center], dtype=float)
        radial_vector /= np.linalg.norm(radial_vector)

        #normal vector of the selected plane
        normal = np.array([np.sin(azimuthal_angle - np.pi / 2) * np.sin(np.pi / 2 - polar_angle), -np.cos(azimuthal_angle - np.pi / 2) * np.sin(np.pi / 2 - polar_angle), np.cos(np.pi / 2 - polar_angle)], dtype=float)

        normal /= np.linalg.norm(normal)

        #calculate the photon-region boundary
        theta_surface = np.linspace(1e-4, np.pi - 1e-4, 100)
        r_surface = np.array([photon_sphere_radius(bh_type, bh_mass, a_star, direction, t, False) for t in theta_surface])

        a = a_star * gravitational_radius(bh_mass)

        #calculate the intersection between the plane and photon-region boundary
        horizontal_normal = np.hypot(normal[0], normal[1])

        if horizontal_normal < 1e-8:
            theta_ring = np.full(100, np.pi / 2)
            r_equator = np.interp(np.pi / 2, theta_surface, r_surface)
            r_ring = np.full_like(phi, r_equator)

            x, y, z = cartesian(bh_mass, r_ring, theta_ring, phi, a_star)

        else:

            plane_angle = np.arctan2(normal[1], normal[0])

            horizontal_normal = np.hypot(normal[0], normal[1])

            #calculate the plane-intersection ratio
            def intersection_ratio(theta):
                r = np.interp(theta, theta_surface, r_surface)
                denominator = np.sqrt(r**2 + a**2) * np.sin(theta) * horizontal_normal
                if abs(denominator) < 1e-14:
                    return np.inf
                return -normal[2] * r * np.cos(theta) / denominator

            #calculate the intersection ratio at sampled angles
            plane_value = np.array([intersection_ratio(t) for t in theta_surface])

            #identify angles that intersect the photon-region surface
            valid = np.abs(plane_value) <= 1.0

            if not np.any(valid):
                raise ValueError("No intersection found between the plane and photon region.")

            valid_indices = np.where(valid)[0]
            first_index = valid_indices[0]
            last_index = valid_indices[-1]

            #refine the first intersection boundary
            if first_index > 0:
                theta_start = cast(float, opt.brentq(lambda t: abs(intersection_ratio(t)) - 1.0, theta_surface[first_index - 1], theta_surface[first_index], xtol=1e-12))
            else:
                theta_start = cast(float, theta_surface[first_index])

            #refine the second intersection boundary
            if last_index < len(theta_surface) - 1:
                theta_end = cast(float, opt.brentq(lambda t: abs(intersection_ratio(t)) - 1.0, theta_surface[last_index], theta_surface[last_index + 1], xtol=1e-12))
            else:
                theta_end = cast(float, theta_surface[last_index])

            #generate additional points within the intersection boundaries
            theta_valid = np.linspace(theta_start, theta_end, 200)

            theta_valid = np.unique(theta_valid)

            #calculate the photon-region radius at each angle
            r_valid = np.interp(theta_valid, theta_surface, r_surface)

            #calculate the two azimuthal branches
            ratio = np.array([intersection_ratio(t) for t in theta_valid])

            ratio = np.clip(ratio, -1.0, 1.0)
            phi_offset = np.arccos(ratio)

            phi_1 = plane_angle + phi_offset
            phi_2 = plane_angle - phi_offset

            #calculate Cartesian coordinates of both branches
            x1, y1, z1 = cartesian(bh_mass, r_valid, theta_valid, phi_1, a_star)

            x2, y2, z2 = cartesian(bh_mass, r_valid[::-1], theta_valid[::-1], phi_2[::-1], a_star)

            #combine the branches into one continuous intersection curve
            x = np.concatenate((x1, x2))
            y = np.concatenate((y1, y2))
            z = np.concatenate((z1, z2))

        #draw the photon-ring cross-section
        ax.plot(x, y, z, color=color, linewidth=2)

        #find the point on the ring nearest to the selected radial direction
        points = np.column_stack((x, y, z))
        label_index = np.argmax(points @ radial_vector)

        x_text, y_text, z_text = points[label_index]

        # drawing the arrow for the photon ring
        ax.plot([x_text, x_text * 1.6], [y_text, y_text * 1.6], [z_text, z_text * 1.3], color=color)

        # calculating space-time velocity at the photon ring
        fda_velocity = frame_dragging_angular_velocity(bh_mass, a_star, r, polar_angle)
        fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, r, polar_angle)
        if np.isclose(fdl_velocity, 0, atol=1e-6, rtol=0):
            fdl_velocity = 0.0

        # adding the photon ring label
        ax.text(x_text * 1.6, y_text * 1.6, z_text * 1.3, f"{text} {round(np.degrees(polar_angle))}°: {length_unit_manager(ring_radius)}\nFrame-dragging coordinate linear speed: {speed_unit_manager(fdl_velocity)}", color=color, path_effects=[pe.withStroke(linewidth=2, foreground="white")], fontsize=10)

    #show the drawings
    plt.pause(1)

def photon_sphere_draw(bh_type, bh_mass, a_star, direction) -> Poly3DCollection:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    and orbital direction,
    then draws the photon sphere in Cartesian coordinates
    and returns the resulting surface.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde') for kerr black holes..

    Returns:
        Poly3DCollection: The drawn photon sphere surface.
    """
    #points from north pole to south pole
    theta = np.linspace(0, np.pi, 100)

    #a turn around the sphere
    phi = np.linspace(0, 2 * np.pi, 100)

    #creating a 2D array of theta and phi and storing them
    theta_grid, phi_grid = np.meshgrid(theta, phi)

    #for a schwarzschild black hole
    if bh_type in ["schw", "1"]:
        #setting the radius or distance to the center
        r_val = photon_sphere_radius(bh_type, bh_mass, a_star, direction, "", False)
        #setting the shape of the array of the distances like theta_grid or phi_grid
        r_grid = np.full_like(theta_grid, r_val)

        #converting arrays of angles and radii into coordinates for plot
        x, y, z = cartesian(bh_mass, r_grid, theta_grid, phi_grid, 0)
        #plot the surface 
        photon_surface = ax.plot_surface(x, y, z, color="red", alpha=0.1, edgecolor="darkred")
    elif bh_type in ["kerr", "2"]:
        #creating a list of radii or distances with the length of the theta and storing each radius based on each angle
        r_by_theta = []
        for t in theta:
            r = photon_sphere_radius(bh_type, bh_mass, a_star, direction, t, False)
            r_by_theta.append(r)

        #creating copies of the array of radii phi times in the rows and one time in the column
        r_grid = np.tile(r_by_theta, (len(phi), 1))

        #converting arrays of angles and radii into coordinates for plot
        x, y, z = cartesian(bh_mass, r_grid, theta_grid, phi_grid, a_star)
        
        if direction == "prograde":
            color = "red"
            edgecolor = "darkred"
        elif direction == "retrograde":
            color = "#ff7f3e"
            edgecolor = "#72391c"

        #plot the surface
        photon_surface = ax.plot_surface(x, y, z, color=color, alpha=0.1, edgecolor=edgecolor)

    plt.pause(0.5)
    return photon_surface

#isco orbitals
def isco_sphere_radius(bh_type, bh_mass, a_star, direction, theta, show) -> float:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    orbital direction, polar angle, and display option,
    then calculates and returns the ISCO sphere Boyer-Lindquist radius.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde') for kerr black holes..
        theta (float): The polar angle in radians.
        show (bool): Determines whether the ISCO sphere's
                     Boyer-Lindquist and Cartesian radii,
                     frame-dragging linear speed,
                     and distance from the outer event horizon
                     are displayed and saved in statistics.

    Returns:
        float: The calculated ISCO sphere Boyer-Lindquist radius in meters.
    """
    outer_ev = outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False)
    if bh_type in ["schw", "1"]:
        isco_radius = (gravitational_radius(bh_mass) * 6)
        if show == True:
            print(Fore.LIGHTGREEN_EX + f"ISCO Sphere Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(isco_radius)}", end="\n")
            statistics(f"ISCO Sphere Radius at {round(np.degrees(theta))}°", length_unit_manager(isco_radius))
            print(Fore.LIGHTRED_EX + f"it's about: {Fore.RESET} {length_unit_manager(isco_radius-outer_ev)} {Fore.LIGHTRED_EX} from the Outer Event Horizon.", end="\n")
            statistics(f"ISCO Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(isco_radius-outer_ev))
            print(Fore.RED + "----------------------------------------" + Fore.RESET)

    elif bh_type in ["kerr", "2"]:
        if a_star >= 0.999999999999996 and direction == "prograde":
            a_star = 0.999999999999996

        m = gravitational_radius(bh_mass)

        roots = []

        #creating 12000 possible radii to check if it's the ISCO ring or not
        r_possible_values = np.linspace(np.nextafter(outer_event_horizon_radius(bh_type, bh_mass, a_star, theta, False), np.inf), m * 9, 12000)

        tolerance = 1e-10

        if np.isclose(theta, 0) or np.isclose(theta, np.pi):
            equation = lambda r: polar_isco_equation(bh_mass, a_star, r)
        else:
            equation = lambda r: isco_equation(bh_mass, a_star, r, direction, theta)

        f1 = equation(r_possible_values[0])

        for r1, r2 in zip(r_possible_values[:-1], r_possible_values[1:]):
            f2 = equation(r2)

            if not np.isfinite(f1) or not np.isfinite(f2):
                f1 = f2
                continue

            if abs(f1) < tolerance:
                root = r1
            elif abs(f2) < tolerance:
                root = r2
            elif f1 * f2 < 0:
                root = opt.brentq(equation, r1, r2)
            else:
                f1 = f2
                continue

            if not roots or abs(root - roots[-1]) > tolerance:
                roots.append(root)

            f1 = f2

        match direction:
            case "prograde":
                isco_radius = min(roots)
                if show == True:
                    print(Fore.LIGHTGREEN_EX + f"Prograde ISCO Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(isco_radius)}", end="\n")
                    statistics(f"Prograde ISCO Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°", length_unit_manager(isco_radius))
                    print(Fore.LIGHTCYAN_EX + f"Prograde ISCO Max Cartesian Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta))}", end="\n")
                    statistics(f"Prograde ISCO Max Cartesian Radius at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta)))
            case "retrograde":
                isco_radius = max(roots)
                if show == True:
                    print(Fore.LIGHTGREEN_EX + f"Retrograde ISCO Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(isco_radius)}", end="\n")
                    statistics(f"Retrograde ISCO Max Boyer-Lindquist Radius at {round(np.degrees(theta))}°", length_unit_manager(isco_radius))
                    print(Fore.LIGHTCYAN_EX + f"Retrograde ISCO Max Cartesian Radius at {round(np.degrees(theta))}°: {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta))}", end="\n")
                    statistics(f"Retrograde ISCO Max Cartesian Radius at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta)))

        if show == True:
            fda_velocity = frame_dragging_angular_velocity(bh_mass, a_star, isco_radius, theta)
            fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, isco_radius, theta)
            if np.isclose(fdl_velocity, 0, atol=1e-6, rtol=0):
                fdl_velocity = 0.0
            print(Fore.RED + f"Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°: {Fore.RESET} {speed_unit_manager(fdl_velocity)}", end="\n")
            match direction:
                case "prograde":
                    statistics(f"Prograde ISCO Sphere Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°", speed_unit_manager(fdl_velocity))
                case "retrograde":
                    statistics(f"Retrograde ISCO Sphere Frame-dragging coordinate linear speed at {round(np.degrees(theta))}°", speed_unit_manager(fdl_velocity))

    if show == True:
        print("         ********************            ") 
        print(Fore.LIGHTRED_EX + f"it's about {Fore.RESET} {length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta)-cartesian_radius(bh_mass, outer_ev, a_star, theta))} {Fore.LIGHTRED_EX} from the Outer Event Horizon.")
        match direction:
            case "prograde":
                statistics(f"Prograde ISCO Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta)-cartesian_radius(bh_mass, outer_ev, a_star, theta)))
            case "retrograde":
                statistics(f"Retrograde ISCO Sphere Distance from the Event Horizon at {round(np.degrees(theta))}°", length_unit_manager(cartesian_radius(bh_mass, isco_radius, a_star, theta)-cartesian_radius(bh_mass, outer_ev, a_star, theta)))
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    return isco_radius

def isco_ring_draw(bh_type, bh_mass, a_star, direction, polar_angle, azimuthal_angle) -> None:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    orbital direction, polar angle, and azimuthal angle,
    then draws the ISCO ring in Cartesian coordinates.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde') for kerr black holes.
        polar_angle (float): The polar angle of the ISCO ring in radians.
        azimuthal_angle (float): The azimuthal angle of the ISCO ring in radians.

    Returns:
        None: This function does not return a value.
    """
    #setting the amount of the ring inclination
    inclination = np.pi / 2 - polar_angle

    #a turn around the ISCO
    phi = np.linspace(0, 2 * np.pi, 100)
    
    #getting radius from ISCO function
    r = isco_sphere_radius(bh_type, bh_mass, a_star, direction, polar_angle, False)

    if bh_type in ["schw", "1"]:
        #converting angles and radii into coordinates
        x, y, z = cartesian(bh_mass, r, np.pi / 2, phi, a_star)

        #rotate the ring around the x-axis
        y_rot = y * np.cos(inclination) - z * np.sin(inclination)
        z_rot = y * np.sin(inclination) + z * np.cos(inclination)

        y = y_rot
        z = z_rot

        # rotate the ring around z-axis
        x_rot = x * np.cos(azimuthal_angle - np.pi / 2) - y * np.sin(azimuthal_angle - np.pi / 2)
        y_rot = x * np.sin(azimuthal_angle - np.pi / 2) + y * np.cos(azimuthal_angle - np.pi / 2)

        x = x_rot
        y = y_rot

        text = "The ISCO Radius at"

        #creatig the black hole's ISCO shpere
        ax.plot(x, y, z, color="#4cbb17", linewidth=1)

        x_text = r * np.sin(polar_angle)
        y_text = r * np.cos(polar_angle)
        z_text = 0

        #rotate text position around x-axis
        y_rot = y_text * np.cos(inclination) - z_text * np.sin(inclination)
        z_rot = y_text * np.sin(inclination) + z_text * np.cos(inclination)

        y_text = y_rot
        z_text = z_rot

        #rotate text position around z-axis
        x_rot = x_text * np.cos(azimuthal_angle - np.pi / 2) - y_text * np.sin(azimuthal_angle - np.pi / 2)
        y_rot = x_text * np.sin(azimuthal_angle - np.pi / 2) + y_text * np.cos(azimuthal_angle - np.pi / 2)

        x_text = x_rot
        y_text = y_rot

        #drawing the arrow for ISCO sphere
        ax.plot([x_text, x_text * 1.3], [y_text, y_text * 1.3], [z_text, z_text], color="#4cbb17")

        #adding the text for ISCO sphere
        ax.text(x_text * 1.3, y_text * 1.3, z_text, f"{text} {round(np.degrees(polar_angle))}°: " f"{length_unit_manager(r)}", color="#4cbb17", path_effects=[pe.withStroke(linewidth=2, foreground="white")], fontsize=10)
    elif bh_type in ["kerr", "2"]:
        match direction:
            case "prograde":
                text = "Co-Rotating ISCO Max Cartesian Radius at"
                color = "#4cbb17"
            case "retrograde":
                text = "Counter-Rotating Max Cartesian ISCO Radius at"
                color = "#0b6623"

        #creating the ISCO ring
        #calculate the ISCO surface
        theta_surface = np.linspace(1e-4, np.pi - 1e-4, 100)
        r_surface = np.array([isco_sphere_radius(bh_type, bh_mass, a_star, direction, t, False) for t in theta_surface])

        a = a_star * gravitational_radius(bh_mass)

        #normal vector of the selected plane
        normal = np.array([np.sin(azimuthal_angle - np.pi / 2) * np.sin(np.pi / 2 - polar_angle), -np.cos(azimuthal_angle - np.pi / 2) * np.sin(np.pi / 2 - polar_angle), np.cos(np.pi / 2 - polar_angle)], dtype=float)
        normal /= np.linalg.norm(normal)

        #calculate the intersection between the plane and ISCO boundary
        horizontal_normal = np.hypot(normal[0], normal[1])

        if horizontal_normal < 1e-8:
            theta_ring = np.full_like(phi, np.pi / 2)
            r_ring = np.full_like(phi, np.interp(np.pi / 2, theta_surface, r_surface))
            x, y, z = cartesian(bh_mass, r_ring, theta_ring, phi, a_star)
        else:
            plane_angle = np.arctan2(normal[1], normal[0])

            #calculate the plane-intersection ratio
            def intersection_ratio(theta):
                radius = np.interp(theta, theta_surface, r_surface)
                denominator = np.sqrt(radius**2 + a**2) * np.sin(theta) * horizontal_normal

                if abs(denominator) < 1e-14:
                    return np.inf

                return -normal[2] * radius * np.cos(theta) / denominator

            #calculate the intersection ratio at sampled angles
            plane_value = np.array([intersection_ratio(t) for t in theta_surface])

            #identify angles that intersect the ISCO surface
            valid = np.abs(plane_value) <= 1.0

            if not np.any(valid):
                raise ValueError("No intersection found between the plane and ISCO surface.")

            valid_indices = np.where(valid)[0]
            first_index = valid_indices[0]
            last_index = valid_indices[-1]

            #refine the first intersection boundary
            if first_index > 0:
                theta_start = cast(float, opt.brentq(lambda t: abs(intersection_ratio(t)) - 1.0, theta_surface[first_index - 1], theta_surface[first_index], xtol=1e-12))
            else:
                theta_start = cast(float, theta_surface[first_index])

            #refine the second intersection boundary
            if last_index < len(theta_surface) - 1:
                theta_end = cast(float, opt.brentq(lambda t: abs(intersection_ratio(t)) - 1.0, theta_surface[last_index], theta_surface[last_index + 1], xtol=1e-12))
            else:
                theta_end = cast(float, theta_surface[last_index])

            #generate additional points within the intersection boundaries
            theta_valid = np.linspace(theta_start, theta_end, 200)

            #calculate the ISCO radius at each angle
            r_valid = np.interp(theta_valid, theta_surface, r_surface)

            #calculate the two azimuthal branches
            ratio = np.array([intersection_ratio(t) for t in theta_valid])
            ratio = np.clip(ratio, -1.0, 1.0)
            phi_offset = np.arccos(ratio)
            phi_1 = plane_angle + phi_offset
            phi_2 = plane_angle - phi_offset

            #calculate Cartesian coordinates of both branches
            x1, y1, z1 = cartesian(bh_mass, r_valid, theta_valid, phi_1, a_star)
            x2, y2, z2 = cartesian(bh_mass, r_valid[::-1], theta_valid[::-1], phi_2[::-1], a_star)

            #combine the branches into one continuous intersection curve
            x = np.concatenate((x1, x2))
            y = np.concatenate((y1, y2))
            z = np.concatenate((z1, z2))

        #creatig the black hole's ISCO radius
        ax.plot(x, y, z, color=color, linewidth=1)

        #find the ring point nearest to the selected radial direction
        target_x, target_y, target_z = cartesian(bh_mass, r, polar_angle, azimuthal_angle, a_star)
        points = np.column_stack((x, y, z))
        target = np.array([target_x, target_y, target_z])
        label_index = np.argmin(np.linalg.norm(points - target, axis=1))

        x_text, y_text, z_text = points[label_index]

        #drawing the arrow for ISCO sphere
        ax.plot([x_text, x_text * 1.3], [y_text, y_text * 1.3], [z_text, z_text * 1.3], color=color)

        #adding space-time velocity at ISCO
        fda_velocity = frame_dragging_angular_velocity(bh_mass, a_star, r, polar_angle)
        fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, r, polar_angle)
        if np.isclose(fdl_velocity, 0, atol=1e-6, rtol=0):
            fdl_velocity = 0.0

        #adding the text for co-rotating ISCO sphere
        ax.text(x_text * 1.3, y_text * 1.3, z_text * 1.3, f"{text} {round(np.degrees(polar_angle))}°: " f"{length_unit_manager(cartesian_radius(bh_mass, r, a_star, polar_angle))} \n Frame Dragging Velocity: {speed_unit_manager(fdl_velocity)}", color=color, path_effects=[pe.withStroke(linewidth=2, foreground="white")], fontsize=10)
    #show the drawings
    plt.pause(1)

def isco_sphere_draw(bh_type, bh_mass, a_star, direction) -> Poly3DCollection:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    and orbital direction,
    then draws the ISCO sphere in Cartesian coordinates
    and returns the resulting surface.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde') for kerr black holes.

    Returns:
        Poly3DCollection: The drawn ISCO sphere surface.
    """
    #points from north pole to south pole
    theta = np.linspace(0, np.pi, 100)

    #a turn around the sphere
    phi = np.linspace(0, 2 * np.pi, 100)

    #creating a 2D array of theta and phi and storing them
    theta_grid, phi_grid = np.meshgrid(theta, phi)

    #for a schwarzschild black hole
    if bh_type in ["schw", "1"]:
        #setting the radius or distance to the center
        r_val = isco_sphere_radius(bh_type, bh_mass, a_star, direction, "", False)
        #setting the shape of the array of the distances like theta_grid or phi_grid
        r_grid = np.full_like(theta_grid, r_val)

        #converting arrays of angles and radii into coordinates for plot
        x, y, z = cartesian(bh_mass, r_grid, theta_grid, phi_grid, 0)
        #plot the surface 
        isco_surface = ax.plot_surface(x, y, z, color="#4cbb17", alpha=0.1, edgecolor="#2A670D")
    elif bh_type in ["kerr", "2"]:
        #creating a list of radii or distances with the length of the theta and storing each radius based on each angle
        r_by_theta = []
        for t in theta:
            r = isco_sphere_radius(bh_type, bh_mass, a_star, direction, t, False)
            r_by_theta.append(r)

        #creating copies of the array of radii phi times in the rows and one time in the column
        r_grid = np.tile(r_by_theta, (len(phi), 1))

        #converting arrays of angles and radii into coordinates for plot
        x, y, z = cartesian(bh_mass, r_grid, theta_grid, phi_grid, a_star)
        
        if direction == "prograde":
            color = "#4cbb17"
            edgecolor = "#2A670D"
        elif direction == "retrograde":
            color = "#0b6623"
            edgecolor = "#104d20"

        #plot the surface
        isco_surface = ax.plot_surface(x, y, z, color=color, alpha=0.1, edgecolor=edgecolor)

    plt.pause(0.5)
    return isco_surface

#object experience
def stationary_object_xp_info_print(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle, show) -> tuple[float, float, float, float, float, float, float, float]:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    distance, polar and azimuthal angles, and display option,
    then calculates and returns the stationary object's Cartesian coordinates,
    distances from the black hole's center, outer event horizon,
    and outer ergosphere, and frame-dragging linear velocity.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float): The object's Boyer-Lindquist radial distance in meters.
        s_polar_angle (float): The object's polar angle in radians.
        s_azimuthal_angle (float): The object's azimuthal angle in radians.
        show (bool): Determines whether the stationary object's information
                     is displayed.

    Returns:
        tuple: Contains 8 calculated values:
               x_center (float): The object's Cartesian X coordinate in meters.
               y_center (float): The object's Cartesian Y coordinate in meters.
               z_center (float): The object's Cartesian Z coordinate in meters.
               outer_ev (float): The outer event horizon Boyer-Lindquist radius in meters.
               object_cartesian_distance_from_bh_center (float):
                   The object's Cartesian distance from the black hole's center in meters.
               object_cartesian_distance_from_horizon (float):
                   The object's Cartesian distance from the outer event horizon in meters.
               object_cartesian_distance_from_ergosphere (float):
                   The object's Cartesian distance from the outer ergosphere in meters.
               fdl_velocity (float): The frame-dragging coordinate linear speed in meters-per-second.
    """
    x_center, y_center, z_center = cartesian(bh_mass, distance, s_polar_angle, s_azimuthal_angle, a_star)
    
    outer_ev = outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False)

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Outer Event Horizon:", end="\n")
        print(Fore.LIGHTGREEN_EX + f"Outer Event Horizon Boyer-Lindquist Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(outer_ev)}.", end="\n")
        print(Fore.LIGHTCYAN_EX + f"Outer Event Horizon Cartesian Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, outer_ev, a_star, s_polar_angle))}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    outer_er = outer_ev if bh_type in ["schw", "1"] else outer_ergosphere_radius(bh_mass, a_star, s_polar_angle, False)

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Outer Ergosphere:", end="\n")
        print(Fore.LIGHTGREEN_EX + f"Outer Ergosphere Boyer-Lindquist Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(outer_er)}.", end="\n")
        print(Fore.LIGHTCYAN_EX + f"Outer Ergosphere Cartesian Radius the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, outer_er, a_star, s_polar_angle))}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    object_cartesian_distance_from_bh_center = np.sqrt(x_center**2 + y_center**2 + z_center**2)

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Object is at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}° {Fore.LIGHTMAGENTA_EX} and the Azimuthal Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_azimuthal_angle))}°{Fore.RESET}.")

    if show == True:
        print(Fore.LIGHTCYAN_EX + f"Object's Cartesian Distance from the Black Hole's Center: {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_bh_center)}.", end="\n")

    object_cartesian_distance_from_horizon = object_cartesian_distance_from_bh_center - cartesian_radius(bh_mass, outer_ev, a_star, s_polar_angle)

    if show == True:
        print(Fore.LIGHTCYAN_EX + f"Object's Cartesian Distance from the Outer Event Horizon: {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_horizon)}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    object_cartesian_distance_from_ergosphere = object_cartesian_distance_from_bh_center - cartesian_radius(bh_mass, outer_er, a_star, s_polar_angle)

    if show == True:
        if object_cartesian_distance_from_ergosphere > 0:
            print(Fore.LIGHTCYAN_EX + f"Object's Cartesian Distance from the Outer Ergosphere:{Fore.RESET}{length_unit_manager(object_cartesian_distance_from_ergosphere)}.", end="\n")
        elif object_cartesian_distance_from_ergosphere < 0:
            print(Fore.LIGHTCYAN_EX + f"Object's Cartesian Distance from the Outer Ergosphere:{Fore.RED} NEGATIVE!{Fore.RESET}{length_unit_manager(np.abs(object_cartesian_distance_from_ergosphere))}.", end="\n")
        else:
            print(Fore.LIGHTCYAN_EX + f"Warning! Object is on the Surface of the Outer Ergosphere!", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    if show == True:
        if bh_type in ["kerr", "2"] and object_cartesian_distance_from_ergosphere <= 0:
            print(f"{Fore.RED}Object CAN'T be Stationary inside the Black Hole's Ergosphere!!\n"
                f"{Fore.LIGHTGREEN_EX}Stationary Object at a Distance of {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_bh_center)}{Fore.LIGHTGREEN_EX} from the Black Hole's Center{Fore.RESET}.\n"
                    f"and {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_horizon)}{Fore.LIGHTGREEN_EX} from the Outer Horizon.")
        else:
            print(f"{Fore.LIGHTGREEN_EX}Stationary Object Can be at a Distance of {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_bh_center)}{Fore.LIGHTGREEN_EX} from the Black Hole's Center{Fore.RESET}.\n"
                f"and {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_horizon)}{Fore.LIGHTGREEN_EX} from the Outer Horizon{Fore.RESET}.")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    fda_velocity = 0 if bh_type in ["schw", "1"] else frame_dragging_angular_velocity(bh_mass, a_star, distance, s_polar_angle)
    fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, distance, s_polar_angle)

    if show == True:
        if bh_type in ["schw", "1"]:
            print(f"{Fore.LIGHTGREEN_EX}No Frame Dragging for a Schwarzschild Black Hole.{Fore.RESET}")
        elif bh_type in ["kerr", "2"]:
            print(f"{Fore.LIGHTGREEN_EX}Frame-dragging coordinate linear speed: {Fore.RESET}{speed_unit_manager(fdl_velocity)}.")

    return (
        x_center, y_center, z_center,
        outer_ev,
        object_cartesian_distance_from_bh_center,
        object_cartesian_distance_from_horizon,
        object_cartesian_distance_from_ergosphere,
        fdl_velocity
    )

def stationary_object_xp_draw(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle) -> tuple[object, Text, float, float, float, Poly3DCollection]:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    distance, polar and azimuthal angles from the function 'stationary_object_xp_info_print()',
    then draws the stationary object in Cartesian coordinates,
    including its directional arrow and information text.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float): The radial distance from the black hole's center in meters.
        s_polar_angle (float): The stationary object's polar angle in radians.
        s_azimuthal_angle (float): The stationary object's azimuthal angle in radians.

    Returns:
        tuple: Contains 6 values:
               stationary_arrow (list[Line3D]): The stationary object's directional arrow.
               stationary_text (Text): The stationary object's information text.
               x_center (float): The object's Cartesian X coordinate in meters.
               y_center (float): The object's Cartesian Y coordinate in meters.
               z_center (float): The object's Cartesian Z coordinate in meters.
               object (Poly3DCollection): The drawn stationary object surface.
    """
    object_data = stationary_object_xp_info_print(bh_type, bh_mass, a_star, distance, s_polar_angle, s_azimuthal_angle, False)

    x_center, y_center, z_center = object_data[:3]

    outer_ev, object_cartesian_distance_from_bh_center, object_cartesian_distance_from_horizon, object_cartesian_distance_from_ergosphere = object_data[3:7]

    if bh_type in ["kerr", "2"] and object_cartesian_distance_from_ergosphere <= 0:
        edgecolor = "red"
        text = f"Object CAN'T be Stationary inside the Black Hole's Ergosphere!!\n Stationary Object at a Distance of {length_unit_manager(object_cartesian_distance_from_bh_center)} from the Black Hole's Center.\n and {length_unit_manager(object_cartesian_distance_from_horizon)} from the Outer Horizon."
    else:
        edgecolor = "green"
        text = f"Stationary Object at a Distance of {length_unit_manager(object_cartesian_distance_from_bh_center)} from the Black Hole's Center.\n and {length_unit_manager(object_cartesian_distance_from_horizon)} from the Outer Horizon."

    #adding space-time velocity
    if bh_type in ["schw", "1"]:
        fd_text = "No Frame Dragging."
    elif bh_type in ["kerr", "2"]:
        fdl_velocity = object_data[7]
        fd_text = f"Frame-dragging coordinate linear speed: {speed_unit_manager(fdl_velocity)}."
    
    sphere_theta = np.linspace(0, np.pi, 20)
    sphere_phi = np.linspace(0, 2 * np.pi, 20)

    sphere_theta, sphere_phi = np.meshgrid(sphere_theta, sphere_phi)

    x = x_center + (outer_ev / 60) * np.sin(sphere_theta) * np.cos(sphere_phi)
    y = y_center + (outer_ev / 60) * np.sin(sphere_theta) * np.sin(sphere_phi)
    z = z_center + (outer_ev / 60) * np.cos(sphere_theta)

    object = ax.plot_surface(x, y, z, color="black", alpha=1, edgecolor=edgecolor, linewidth=0.15)

    x = x_center / distance
    y = y_center / distance
    z = z_center / distance

    #drawing the arrow for the object
    stationary_arrow = ax.plot([x_center, x_center + (x * (outer_ev / 2))], [y_center, y_center + (y * (outer_ev / 2))], [z_center, z_center + (z * (outer_ev / 2))], color="black", linewidth=1)

    #adding the text for the object
    stationary_text = ax.text(x_center + (x * (outer_ev / 2)) , y_center + (y * (outer_ev / 2)), z_center + (z * (outer_ev / 2)), f"{text} \n {fd_text}", 
                              color="white", path_effects=[pe.withStroke(linewidth=1.6, foreground="black")], fontsize=10)

    ax.set_box_aspect([1, 1, 1])
    
    #show the object
    plt.pause(0.5)

    return stationary_arrow, stationary_text, x_center, y_center, z_center, object

def orbiting_object_xp_info_print(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, show) -> tuple[float, float, float, float, float, float, float, float, float]:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    distance, orbital direction, polar and azimuthal angles, and display option,
    then calculates and returns the orbiting object's Cartesian coordinates,
    distances from the black hole's center and outer event horizon,
    outer event horizon radius, photon ring radius, ISCO ring radius,
    and frame-dragging linear velocity.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float): The radial distance from the black hole's center in meters.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        s_polar_angle (float): The orbiting object's polar angle in radians.
        s_azimuthal_angle (float): The orbiting object's azimuthal angle in radians.
        show (bool): Determines whether the orbiting object's information
                     is displayed and saved in statistics.

    Returns:
        tuple: Contains nine calculated values:
               x_center (float): The object's Cartesian X coordinate in meters.
               y_center (float): The object's Cartesian Y coordinate in meters.
               z_center (float): The object's Cartesian Z coordinate in meters.
               outer_ev (float): The outer event horizon Boyer-Lindquist radius in meters.
               photon_ring (float): The photon ring Boyer-Lindquist radius in meters.
               isco_ring (float): The ISCO ring Boyer-Lindquist radius in meters.
               object_cartesian_distance_from_bh_center (float):
                   The object's Cartesian distance from the black hole's center in meters.
               object_cartesian_distance_from_horizon (float):
                   The object's Cartesian distance from the outer event horizon in meters.
               fdl_velocity (float): The frame-dragging coordinate linear speed in meters-per-second.
    """
    x_center, y_center, z_center = cartesian(bh_mass, distance, s_polar_angle, s_azimuthal_angle, a_star)

    outer_ev = outer_event_horizon_radius(bh_type, bh_mass, a_star, s_polar_angle, False)

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Outer Event Horizon:", end="\n")
        print(Fore.LIGHTGREEN_EX + f"Outer Event Horizon Boyer-Lindquist Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(outer_ev)}.", end="\n")
        print(Fore.LIGHTCYAN_EX + f"Outer Event Horizon Cartesian Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, outer_ev, a_star, s_polar_angle))}{Fore.RESET}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    photon_ring = photon_sphere_radius(bh_type, bh_mass, a_star, direction, s_polar_angle, False)

    isco_ring = isco_sphere_radius(bh_type, bh_mass, a_star, direction, s_polar_angle, False)

    match bh_type:
        case "schw" | "1":
            photon_text = "Photon"
            isco_text = "ISCO"
        case "kerr" | "2":
            match direction:
                case "prograde":
                    photon_text = "Co-Rotating Photon"
                    isco_text = "Co-Rotating ISCO"
                case "retrograde":
                    photon_text = "Counter-Rotating Photon"
                    isco_text = "Counter-Rotating ISCO"

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Photon Ring:", end="\n")
        print(Fore.LIGHTGREEN_EX + f"{photon_text} Ring Boyer-Lindquist Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(photon_ring)}.", end="\n")
        print(Fore.LIGHTCYAN_EX + f"{photon_text} Ring Cartesian Radius the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle))}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

        print(Fore.LIGHTMAGENTA_EX + f"ISCO Ring:", end="\n")
        print(Fore.LIGHTGREEN_EX + f"{isco_text} Ring Boyer-Lindquist Radius at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(isco_ring)}.", end="\n")
        print(Fore.LIGHTCYAN_EX + f"{isco_text} Ring Cartesian Radius the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}°{Fore.LIGHTGREEN_EX}: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, isco_ring, a_star, s_polar_angle))}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)  

    object_cartesian_distance_from_bh_center = np.sqrt(x_center**2 + y_center**2 + z_center**2)

    if show == True:
        print(Fore.LIGHTMAGENTA_EX + f"Orbiting Object is at the Polar Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_polar_angle))}° {Fore.LIGHTMAGENTA_EX} and the Azimuthal Angle of {Fore.LIGHTRED_EX}{np.round(np.degrees(s_azimuthal_angle))}°{Fore.RESET}.")

    if show == True:
        print(Fore.LIGHTCYAN_EX + f"Orbiting Object's Cartesian Distance from the Black Hole's Center: {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_bh_center)}.", end="\n")

    object_cartesian_distance_from_horizon = object_cartesian_distance_from_bh_center - cartesian_radius(bh_mass, outer_ev, a_star, s_polar_angle)

    if show == True:
        print(Fore.LIGHTCYAN_EX + f"Orbiting Object's Cartesian Distance from the Outer Event Horizon: {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_horizon)}.", end="\n")
        print(Fore.RED + "----------------------------------------" + Fore.RESET)

    if show == True:
        if object_cartesian_distance_from_bh_center > cartesian_radius(bh_mass, isco_ring, a_star, s_polar_angle):
            print(Fore.GREEN + f"Object's Orbit is Safe (Beyond {isco_text} Ring):")
        elif cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle) < object_cartesian_distance_from_bh_center <= cartesian_radius(bh_mass, isco_ring, a_star, s_polar_angle):
            print(Fore.YELLOW + f"Object's Orbit is Unstable (Between {photon_text} Ring and {isco_text} Ring):")
        elif cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle) >= object_cartesian_distance_from_bh_center:
            print(Fore.YELLOW + f"Object's Orbit is IMPOSSIBLE!! (Over or Inside the {photon_text} Ring!):")

        print(f"{Fore.RED}{photon_text} Ring: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle))} "
            f"< {Fore.YELLOW}Object Distance From Black Hole's Center: {Fore.RESET}{length_unit_manager(object_cartesian_distance_from_bh_center)} "
            f"< {Fore.LIGHTGREEN_EX}{isco_text} Ring: {Fore.RESET}{length_unit_manager(cartesian_radius(bh_mass, isco_ring, a_star, s_polar_angle))}.", end="\n")

    fda_velocity = 0 if bh_type in ["schw", "1"] else frame_dragging_angular_velocity(bh_mass, a_star, distance, s_polar_angle)
    fdl_velocity = frame_dragging_linear_velocity(bh_mass, a_star, fda_velocity, distance, s_polar_angle)

    if show == True:
        if bh_type in ["schw", "1"]:
            print(f"{Fore.LIGHTGREEN_EX}No Frame Dragging for a Schwarzschild Black Hole.{Fore.RESET}")
        elif bh_type in ["kerr", "2"]:
            print(f"{Fore.LIGHTGREEN_EX}Frame-dragging coordinate linear speed: {Fore.RESET}{speed_unit_manager(fdl_velocity)}.")

    return (
        x_center, y_center, z_center,
        outer_ev, photon_ring, isco_ring,
        object_cartesian_distance_from_bh_center,
        object_cartesian_distance_from_horizon,
        fdl_velocity
    )

def orbiting_object_xp_draw(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, stationary_arrow, stationary_text, x_center, y_center, z_center, object) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Receives the black hole's type, mass, dimensionless spin parameter,
    distance, orbital direction, polar and azimuthal angles,
    and the stationary object's drawing elements and Cartesian coordinates from the function 'orbiting_object_xp_info_print()',
    then replaces the stationary object with the orbiting object,
    draws its orbital ring, directional arrow, and information text,
    and converts the orbital ring's Cartesian coordinates into Boyer-Lindquist coordinates.

    Args:
        bh_type (str): The black hole's type ('schw' or 'kerr').
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float): The radial distance from the black hole's center in meters.
        direction (str): The object's orbital direction ('prograde' or 'retrograde').
        s_polar_angle (float): The orbiting object's polar angle in radians.
        s_azimuthal_angle (float): The orbiting object's azimuthal angle in radians.
        stationary_arrow: The stationary object's directional arrow.
        stationary_text: The stationary object's information text.
        x_center (float): The stationary object's Cartesian X coordinate in meters.
        y_center (float): The stationary object's Cartesian Y coordinate in meters.
        z_center (float): The stationary object's Cartesian Z coordinate in meters.
        object (Poly3DCollection): The stationary object's surface.

    Returns:
        tuple:
            containing 3 NumPy arrays:
            distance_array (np.ndarray): An array of radial coordinates in meters.
            theta_array (np.ndarray): An array of polar angles in radians.
            phi_array (np.ndarray): An array of azimuthal angles in radians.
    """
    #removing arrow and text
    for arrow in stationary_arrow:
        arrow.remove()

    stationary_text.remove()

    object_data = orbiting_object_xp_info_print(bh_type, bh_mass, a_star, distance, direction, s_polar_angle, s_azimuthal_angle, False)

    x_center, y_center, z_center = object_data[:3]

    outer_ev, photon_ring, isco_ring, object_cartesian_distance_from_bh_center, object_cartesian_distance_from_horizon = object_data[3:8]

    if cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle) >= object_cartesian_distance_from_bh_center:
        edgecolor = "red"
    elif cartesian_radius(bh_mass, photon_ring, a_star, s_polar_angle) < object_cartesian_distance_from_bh_center <= cartesian_radius(bh_mass, isco_ring, a_star, s_polar_angle):
        edgecolor = "#fff000"
    else:
        edgecolor = "green"

    object.set_edgecolor(edgecolor)

    match bh_type:
        case "schw" | "1":
            color = "#e0115f"
            text = "Rotating Object's Orbit Cartesian Radius at"

            fd_text = "No Frame Dragging."
            fdl_velocity = 0
        case "kerr" | "2":
            match direction:
                case "prograde":
                    color = "#e0115f"
                    text = "Co-Rotating Object's Orbit Cartesian Radius at"
                case "retrograde":
                    color = "#1160b0"
                    text = "Counter-Rotating Object's Orbit Cartesian Radius at"

            #adding space-time velocity at object's ring
            fdl_velocity = object_data[8]
            fd_text = f"Frame-dragging coordinate linear speed: {speed_unit_manager(fdl_velocity)}."

    #object's radial direction
    r = np.array([x_center, y_center, z_center], dtype=float)
    radius = np.linalg.norm(r)
    r = r / radius

    #match the orbital plane's angular convention
    inclination = np.pi / 2 - s_polar_angle
    azimuth = s_azimuthal_angle - np.pi / 2

    #normal vector of the orbital plane
    normal = np.array([np.sin(azimuth) * np.sin(inclination), -np.cos(azimuth) * np.sin(inclination), np.cos(inclination)])

    normal = normal / np.linalg.norm(normal)

    #the object's position must lie in the orbital plane.
    #project the plane normal so it is perpendicular to the radial vector.
    normal = normal - np.dot(normal, r) * r

    if np.linalg.norm(normal) < 1e-6:
        #at a degenerate orientation, choose a stable perpendicular direction.
        reference = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(reference, r)) > 0.9:
            reference = np.array([0.0, 1.0, 0.0])

        normal = np.cross(r, reference)

    normal = normal / np.linalg.norm(normal)

    #construct an orthonormal basis for the orbital plane
    u = np.cross(normal, r)
    u = u / np.linalg.norm(u)

    #get the object's fixed Boyer-Lindquist radius
    r_bl, _, _ = boyer_lindquist(bh_mass, a_star, x_center, y_center, z_center)

    #kerr spin parameter in meters
    a = a_star * gravitational_radius(bh_mass)

    #create the orbit on the constant Boyer-Lindquist radius surface
    phi = np.linspace(0, 2 * np.pi, 100)

    orbit_direction = (r[:, np.newaxis] * np.cos(phi) + u[:, np.newaxis] * np.sin(phi))

    #calculate the Cartesian radius at each point of the orbit
    radius_array = 1 / np.sqrt(((orbit_direction[0] ** 2 + orbit_direction[1] ** 2) / (r_bl ** 2 + a ** 2)) + (orbit_direction[2] ** 2 / r_bl ** 2))

    x = radius_array * orbit_direction[0]
    y = radius_array * orbit_direction[1]
    z = radius_array * orbit_direction[2]

    #ensure the orbit passes exactly through the object's position
    x[0], y[0], z[0] = x_center, y_center, z_center
    x[-1], y[-1], z[-1] = x_center, y_center, z_center

    ax.plot(x, y, z, color=color, linewidth=2)

    x_text = x_center / distance
    y_text = y_center / distance
    z_text = z_center / distance

    #drawing the arrow for object's orbit ring
    ax.plot([x_center, x_center + (x_text * (outer_ev / 2))], [y_center, y_center + (y_text * (outer_ev / 2))], [z_center, z_center + (z_text * (outer_ev / 2))], color=color)

    #adding the text for object's orbit ring
    ax.text(x_center + (x_text * (outer_ev / 2)) , y_center + (y_text * (outer_ev / 2)), z_center + (z_text * (outer_ev / 2)), f"{text} {round(np.degrees(s_polar_angle))}°: {length_unit_manager(object_cartesian_distance_from_bh_center)} from the Black Hole's Center.\n and {length_unit_manager(object_cartesian_distance_from_horizon)} from the Outer Horizon.\n {fd_text}",
            color=color, path_effects=[pe.withStroke(linewidth=2, foreground="white")], fontsize=10)

    distance_array, theta_array, phi_array = boyer_lindquist(bh_mass, a_star, x, y, z)

    ax.set_box_aspect([1, 1, 1])

    #show the object
    plt.pause(0.5)

    return distance_array, theta_array, phi_array

#velocity calculators

#space_time frame-dragging calculators
def frame_dragging_angular_velocity(bh_mass, a_star, distance, theta) -> np.ndarray | float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    radial distance, and polar angle, then calculates and returns
    the frame-dragging angular velocity.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float | np.ndarray): The radial distance from the black hole's center in meters.
        theta (float | np.ndarray): The polar angle in radians.

    Returns:
        np.ndarray | float: The frame-dragging angular velocity in radians per second.
        Returns 0 if the black hole is not rotating (a_star = 0).
    """
    if a_star != 0:
        dimensionless_radius = distance / gravitational_radius(bh_mass)

        #Δ* (dimensionless Kerr metric parameters)
        delta_star = (dimensionless_radius ** 2) - (2 * dimensionless_radius) + (a_star ** 2)

        #A* (dimensionless Kerr metric parameter)
        A_metric_star = ((dimensionless_radius ** 2) + (a_star ** 2)) ** 2 - ((a_star ** 2) * delta_star * (np.sin(theta) ** 2))

        part1 = (2 * a_star * dimensionless_radius) / A_metric_star
        part2 = c3 / (gravitational_constant * bh_mass)
        l_omega:float = part1 * part2

        return l_omega
    return 0

def frame_dragging_linear_velocity(bh_mass, a_star, omega, radius, theta) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    frame-dragging angular velocity, radial distance, and polar angle,
    then calculates and returns the frame-dragging linear velocity.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        omega (float): The frame-dragging angular velocity in radians per second.
        radius (float): The radial distance from the black hole's center in meters.
        theta (float): The polar angle in radians.

    Returns:
        float: The frame-dragging linear velocity in meters-per-second.
    """
    a = a_star * gravitational_radius(bh_mass)
    fdl_velocity = omega * np.sqrt((radius ** 2) + (a ** 2)) * np.sin(theta)

    return fdl_velocity

def frame_dragging_info_print(fda_velocity, fdl_velocity) -> None:
    """
    Receives the frame-dragging angular and linear velocities,
    then displays and stores the corresponding frame-dragging information.

    Args:
        fda_velocity (float): The frame-dragging angular velocity in radians per second.
        fdl_velocity (float): The frame-dragging linear coordinate velocity in meters per second.

    Returns:
        None: This function only displays frame-dragging information.
    """

    print(Fore.RED + "Frame Dragging Information at the Equator of the Horizon:" + Fore.RESET)
    print("========================================")
    print(Fore.LIGHTGREEN_EX + f"Frame Dragging Orbital Angular Velocity: {Fore.LIGHTBLUE_EX} {fda_velocity:,.6f} rad/s" + Fore.RESET)
    statistics("Frame Dragging Orbital Angular Velocity at the Equator of the Horizon", f"{fda_velocity:,.6f} rad/s")
    print()
    print(Fore.LIGHTGREEN_EX + f"Frame Dragging Orbital Period: {Fore.LIGHTBLUE_EX} {orbital_period(fda_velocity, "", False):,.6f} Second/s" + Fore.RESET)
    statistics("Frame Dragging Orbital Period at the Equator of the Horizon", f"{orbital_period(fda_velocity, "", False):,.6f} Second/s")
    print()
    print(Fore.LIGHTGREEN_EX + f"Space-Time Rotates around the Black Hole: {Fore.LIGHTBLUE_EX} {orbital_frequensy(fda_velocity, "", False):,.6f} Times per Second!" + Fore.RESET)
    statistics("Space-Time Rotates around the Black Hole at the Equator of the Horizon", f"{orbital_frequensy(fda_velocity, "", False):,.6f} Times per Second!")
    print()
    print(Fore.LIGHTGREEN_EX + f"Frame-Dragging Coordinate Speed: {Fore.LIGHTBLUE_EX} {fdl_velocity:,.6f} Meter/s per Second!" + Fore.RESET)
    statistics("Frame-Dragging Coordinate Speed at the Equator of the Horizon", f"{fdl_velocity:,.6f} Meter/s per Second!")
    print()
    print(Fore.LIGHTBLACK_EX + f"{speed_unit_manager(fdl_velocity)}!" + Fore.RESET)
    print()

#object velocity calculators

#orbital angular velocity calculators
def equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, show) -> float:
    """
    Receives the black hole's mass, dimensionless spin parameter,
    gravitational radius, orbital distance, orbital direction, and display option,
    then calculates, prints, and returns the orbital angular velocity.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        distance (float): The orbital distance from the black hole's center in meters.
        direction (str): The object's orbital direction ('prograde' or 'retrograde').
        show (bool): Determines whether the orbital angular velocity is displayed.

    Returns:
        float: The orbital angular velocity in radians-per-second.
    """

    part1 = c3 / (gravitational_constant * bh_mass)
    dimensionless_radius = distance / gravitational_radius(bh_mass)
    match a_star:
        case 0:
            omega = np.sqrt((gravitational_constant * bh_mass) / (distance ** 3))
        case _:
            match direction:
                case "prograde":
                    omega = part1 * (1 / (dimensionless_radius ** (3/2) + a_star))

                case "retrograde":
                    omega = -part1 * (1 / (dimensionless_radius ** (3/2) - a_star))

    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Orbital Angular Velocity: {Fore.LIGHTBLUE_EX} {omega:,.6f} rad/s" + Fore.RESET)
    return omega

def non_equatorial_orbital_angular_velocity(bh_mass, a_star, direction, distance_array, theta_array, phi_array, ell, show) -> np.ndarray | None:
    """
    Receives the black hole's mass, dimensionless spin parameter, orbital direction,
    radial, polar and azimuthal coordinate arrays, dimensionless axial angular momentum,
    and display option, then calculates and returns the coordinate orbital angular
    velocity along the prescribed non-equatorial path around a Kerr black hole.

    The angular velocity is calculated using the conservation of axial angular
    momentum and the normalization condition of the object's four-velocity.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        distance_array (np.ndarray): The radial coordinates along the orbital path in meters.
        theta_array (np.ndarray): The polar coordinates along the orbital path in radians.
        phi_array (np.ndarray): The azimuthal coordinates along the orbital path in radians.
        ell (float): The dimensionless conserved axial angular momentum (L_z / m).
        show (bool): Determines whether the calculated angular velocity is displayed.

    Returns:
        np.ndarray | None: Contains the coordinate orbital angular velocity
                           at each point along the prescribed path in radians per second,
                           or None if no valid angular velocity can be calculated.
    """

    #converting inputs to numpy arrays
    distance_array = np.asarray(distance_array, dtype=float)
    theta_array = np.asarray(theta_array, dtype=float)
    phi_array = np.unwrap(np.asarray(phi_array, dtype=float))

    #validating input arrays
    if not (
        len(distance_array) == len(theta_array) == len(phi_array)
    ) or len(distance_array) < 2:

        print(Fore.LIGHTRED_EX + "Error: Invalid path arrays." + Fore.RESET)
        return None

    if direction not in ("prograde", "retrograde"):

        print(Fore.LIGHTRED_EX + "Error: Invalid orbital direction." + Fore.RESET)
        return None

    #calculating the Kerr spin parameter
    r_g = gravitational_radius(bh_mass)
    a = a_star * r_g

    #calculating Kerr metric parameters
    sigma = distance_array ** 2 + a ** 2 * np.cos(theta_array) ** 2

    delta = (
        distance_array ** 2
        - 2 * r_g * distance_array
        + a ** 2
    )

    A_metric = (
        (distance_array ** 2 + a ** 2) ** 2
        - a ** 2 * delta * np.sin(theta_array) ** 2
    )

    #calculating radial derivatives
    sigma_r = 2 * distance_array

    delta_r = 2 * (distance_array - r_g)

    A_metric_r = (
        4 * distance_array * (distance_array ** 2 + a ** 2)
        - a ** 2 * delta_r * np.sin(theta_array) ** 2
    )

    #calculating radial derivatives of metric components
    g_tt_r = (
        2 * r_g * (sigma - distance_array * sigma_r)
        / sigma ** 2
    )

    g_t_phi_r = (
        -2 * r_g * a * np.sin(theta_array) ** 2
        * (sigma - distance_array * sigma_r)
        / sigma ** 2
    )

    g_phi_phi_r = (
        np.sin(theta_array) ** 2
        * (A_metric_r * sigma - A_metric * sigma_r)
        / sigma ** 2
    )

    g_theta_theta_r = sigma_r

    #calculating the inverse radial metric component
    g_rr_inverse = delta / sigma

    #calculating required Christoffel symbols
    gamma_r_tt = -0.5 * g_rr_inverse * g_tt_r

    gamma_r_t_phi = -0.5 * g_rr_inverse * g_t_phi_r

    gamma_r_phi_phi = -0.5 * g_rr_inverse * g_phi_phi_r

    gamma_r_theta_theta = -0.5 * g_rr_inverse * g_theta_theta_r

    #calculating the polar path derivative
    theta_phi_gradient = np.gradient(theta_array, phi_array)

    #calculating Kerr metric components
    g_tt = -(1 - (2 * r_g * distance_array / sigma))

    g_t_phi = (
        -2 * r_g * a * distance_array
        * np.sin(theta_array) ** 2
        / sigma
    )

    g_phi_phi = (
        A_metric * np.sin(theta_array) ** 2
        / sigma
    )

    #calculating ZAMO angular velocity
    omega_zamo = -c * g_t_phi / g_phi_phi

    #==================================================
    # TIMELIKE FEASIBILITY ANALYSIS
    #==================================================

    #constructing the timelike quadratic inequality
    timelike_A = (
        g_phi_phi
        + sigma * theta_phi_gradient ** 2
    )

    timelike_B = 2 * g_t_phi

    timelike_C = g_tt

    #calculating the discriminant
    timelike_discriminant = (
        timelike_B ** 2
        - 4 * timelike_A * timelike_C
    )

    #checking points with a valid timelike angular velocity range
    timelike_valid = (
        (timelike_discriminant > 0)
        & (timelike_A > 0)
    )

    timelike_invalid_indices = np.flatnonzero(~timelike_valid)

    print("\n--- Timelike Feasibility Analysis ---")

    print(f"Total Points: {len(distance_array)}")

    print(f"Timelike Feasible Points: {np.count_nonzero(timelike_valid)}")

    print(f"Timelike Infeasible Points: {len(timelike_invalid_indices)}")

    print(
        f"Minimum Discriminant: "
        f"{np.min(timelike_discriminant):.12e}"
    )

    print(
        f"Maximum Discriminant: "
        f"{np.max(timelike_discriminant):.12e}"
    )

    #calculating allowed angular velocity ranges
    timelike_lower = np.full_like(distance_array, np.nan)

    timelike_upper = np.full_like(distance_array, np.nan)

    timelike_lower[timelike_valid] = (
        -timelike_B[timelike_valid]
        - np.sqrt(timelike_discriminant[timelike_valid])
    ) / (2 * timelike_A[timelike_valid])

    timelike_upper[timelike_valid] = (
        -timelike_B[timelike_valid]
        + np.sqrt(timelike_discriminant[timelike_valid])
    ) / (2 * timelike_A[timelike_valid])

    print("\n--- Infeasible Timelike Points ---")

    for i in timelike_invalid_indices:

        print(
            f"Index: {i} | "
            f"Radius: {distance_array[i]:.6f} m | "
            f"Theta: {theta_array[i]:.8f} rad | "
            f"Discriminant: {timelike_discriminant[i]:.12e}"
        )

    print("\n--- Allowed Timelike Angular Velocity Ranges ---")

    for i in np.flatnonzero(timelike_valid):

        print(
            f"Index: {i} | "
            f"Lower: {timelike_lower[i] * c:.8e} rad/s | "
            f"Upper: {timelike_upper[i] * c:.8e} rad/s"
        )

    #==================================================
    # RADIAL ACCELERATION AND ORBITAL ANGULAR VELOCITY
    #==================================================

    #calculating quadratic equation coefficients
    coefficient_A = (
        gamma_r_phi_phi
        + gamma_r_theta_theta * theta_phi_gradient ** 2
    )

    coefficient_B = 2 * gamma_r_t_phi

    coefficient_C = gamma_r_tt
    
    
    #initializing the orbital angular velocity array
    omega = np.full_like(distance_array, np.nan, dtype=float)

    #calculating the independent timelike angular velocity intervals
    timelike_A = g_phi_phi + sigma * theta_phi_gradient ** 2
    timelike_B = 2 * g_t_phi
    timelike_C = g_tt

    timelike_discriminant = (
        timelike_B ** 2
        - 4 * timelike_A * timelike_C
    )

    #collecting detailed diagnostic information
    with open("Radial_Timelike_Comparison.txt", "w") as file:

        file.write("========== RADIAL ROOT / TIMELIKE COMPARISON ==========\n")

        for i in range(len(distance_array)):

            file.write(f"\n\n========== INDEX {i} ==========\n")

            file.write(f"Theta: {theta_array[i]:.12e}\n")
            file.write(f"Theta Gradient: {theta_phi_gradient[i]:.12e}\n")

            #calculating the allowed timelike interval
            if timelike_A[i] > 0 and timelike_discriminant[i] > 0:

                sqrt_D = np.sqrt(timelike_discriminant[i])

                omega_lower = (
                    -timelike_B[i] - sqrt_D
                ) / (2 * timelike_A[i])

                omega_upper = (
                    -timelike_B[i] + sqrt_D
                ) / (2 * timelike_A[i])

                file.write("Timelike Interval: EXISTS\n")
                file.write(f"Lower Bound: {omega_lower:.12e}\n")
                file.write(f"Upper Bound: {omega_upper:.12e}\n")

            else:
                omega_lower = np.nan
                omega_upper = np.nan

                file.write("Timelike Interval: DOES NOT EXIST\n")

            #solving the radial acceleration equation
            roots = np.roots([
                coefficient_A[i],
                coefficient_B[i],
                coefficient_C[i]
            ])

            real_roots = roots[
                np.isclose(roots.imag, 0, atol=1e-10)
            ].real

            file.write(f"Real Radial Roots: {len(real_roots)}\n")

            valid_roots = []

            for root_number, root in enumerate(real_roots):

                #calculating the four-velocity norm
                norm = (
                    g_tt[i]
                    + 2 * g_t_phi[i] * root
                    + g_phi_phi[i] * root ** 2
                    + sigma[i] * (theta_phi_gradient[i] * root) ** 2
                )

                file.write(f"\nRoot {root_number + 1}: {root:.12e}\n")
                file.write(f"Four-Velocity Norm: {norm:.12e}\n")

                if np.isfinite(omega_lower) and np.isfinite(omega_upper):

                    inside_interval = omega_lower < root < omega_upper

                    file.write(
                        f"Inside Timelike Interval: {inside_interval}\n"
                    )

                if norm < 0:
                    valid_roots.append(root)

            #selecting orbital direction relative to ZAMO
            if direction == "prograde":

                selected_roots = [
                    root for root in valid_roots
                    if root > omega_zamo[i] / c
                ]

            else:

                selected_roots = [
                    root for root in valid_roots
                    if root < omega_zamo[i] / c
                ]

            file.write(f"\nTimelike Radial Roots: {len(valid_roots)}\n")
            file.write(f"Roots Matching Direction: {len(selected_roots)}\n")

            if selected_roots:

                selected_root = selected_roots[0]
                omega[i] = selected_root * c

                file.write(f"Selected Root: {selected_root:.12e}\n")

            else:
                file.write("Selected Root: NONE\n")

        file.write("\n========== END OF REPORT ==========\n")

    #==================================================
    # FINAL RESULTS
    #==================================================

    invalid_indices = np.flatnonzero(~np.isfinite(omega))

    print("\n--- Orbital Angular Velocity Results ---")

    print(f"Total Points: {len(distance_array)}")

    print(f"Valid Angular Velocity Points: {np.count_nonzero(np.isfinite(omega))}")

    print(f"Invalid Angular Velocity Points: {len(invalid_indices)}")

    for i in invalid_indices:

        print(
            f"Index: {i} | "
            f"Radius: {distance_array[i]:.6f} m | "
            f"Theta: {theta_array[i]:.8f} rad"
        )

    #checking whether any valid angular velocity exists
    if not np.any(np.isfinite(omega)):

        print(
            Fore.LIGHTRED_EX
            + "Error: No valid orbital angular velocity could be calculated."
            + Fore.RESET
        )

        return None

    #calculating the mean of valid angular velocities
    average_omega = np.nanmean(omega)

    if show == True:

        print(
            Fore.LIGHTGREEN_EX
            + f"Average Orbital Angular Velocity: "
            + Fore.LIGHTBLUE_EX
            + f"{average_omega:,.6f} rad/s"
            + Fore.RESET
        )

    return omega

def spherical_kerr_orbit_constants(bh_mass, a_star, direction, distance, theta_array, show) -> tuple[float, float, float, float]:
    """
    Receives the black hole's mass, dimensionless spin parameter, orbital direction,
    radial distance, polar coordinate array, and display option,
    then calculates and returns the conserved orbital energy,
    dimensionless axial angular momentum, Carter constant,
    and radial stability indicator of a spherical Kerr orbit.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        distance (float): The radial distance from the black hole's center in meters.
        theta_array (np.ndarray): The polar coordinates along the prescribed
                                  orbital path in radians.
        show (bool): Determines whether the calculated orbital constants are displayed.

    Returns:
        tuple: Contains four calculated values:
               E (float): The conserved orbital energy per unit rest mass.
               ell (float): The dimensionless conserved axial angular momentum.
               q (float): The dimensionless Carter constant.
               radial_second_derivative (float):
                   The second derivative of the radial potential,
                   used to evaluate the radial stability of the spherical orbit.
    """
    #converting the polar angle array to a numpy array
    theta_array = np.asarray(theta_array, dtype=float)

    #extracting the polar motion range
    theta_min = np.min(theta_array)
    theta_max = np.max(theta_array)

    #checking the polar symmetry of the prescribed orbit
    if not np.isclose(theta_max, np.pi - theta_min, rtol=0, atol=1e-3):
        raise ValueError("The prescribed orbit is incompatible with a spherical Kerr reference orbit.")

    #calculating the spherical orbit parameters
    m = gravitational_radius(bh_mass)
    r0 = distance
    x0 = r0 / m
    alpha = a_star

    #determining the polar turning angle
    theta_turn = theta_min

    #setting the orbital direction
    direction_sign = 1.0 if direction == "prograde" else -1.0

    #printing the orbital parameters
    print(f"r/m = {x0:.6f} | r = {r0:.6e} m | m = {m:.6e} m")

    #generating initial guesses
    if x0 > 3:
        E0 = np.sqrt((x0 - 2) ** 2 / (x0 * (x0 - 3)))
        j0 = x0 / np.sqrt(x0 - 3)
        ell0 = direction_sign * j0 * np.sin(theta_turn)
        q0 = j0 ** 2 - ell0 ** 2
        initial_guesses = [[E0, ell0, q0]]
    else:
        initial_guesses = [[1.0, direction_sign * 5.0, 10.0], [2.0, direction_sign * 5.0, 20.0], [3.0, direction_sign * 7.0, 30.0], [0.8, direction_sign * 3.0, 10.0]]

    #defining the radial potential equations
    def radial_equations(E, ell, q):

        delta = x0 ** 2 - 2 * x0 + alpha ** 2
        p = E * (x0 ** 2 + alpha ** 2) - alpha * ell
        b = (ell - alpha * E) ** 2 + q

        radial_potential = p ** 2 - delta * (x0 ** 2 + b)

        radial_derivative = (4 * x0 * E * p - 2 * (x0 - 1) * (x0 ** 2 + b) - 2 * x0 * delta)

        return radial_potential, radial_derivative

    #defining the spherical orbit equations
    def spherical_orbit_equations(constants):

        E, ell, q = constants

        radial_potential, radial_derivative = radial_equations(E, ell, q)

        #calculating the polar potential
        if np.isclose(theta_turn, 0, atol=1e-8):
            polar_potential = q - alpha ** 2 * (1 - E ** 2)
        else:
            polar_potential = q - (np.cos(theta_turn) ** 2 * (alpha ** 2 * (1 - E ** 2) + ell ** 2 / np.sin(theta_turn) ** 2))

        #normalizing the spherical orbit equations
        return (radial_potential / x0 ** 4, radial_derivative / x0 ** 3, polar_potential / max(1, x0 ** 2))

    #solving the spherical orbit equations
    result = None

    for initial_guess in initial_guesses:
        candidate = opt.root(spherical_orbit_equations, initial_guess)
        if candidate.success and np.all(np.isfinite(candidate.x)) and np.allclose(spherical_orbit_equations(candidate.x), 0, rtol=0, atol=1e-8) and direction_sign * candidate.x[1] > 0:
            result = candidate
            break

    if result is None:
        raise ValueError("Failed to solve the spherical Kerr orbit equations.")

    #extracting the spherical orbit constants
    E, ell, q = result.x

    #calculating the second radial derivative
    delta = x0 ** 2 + alpha ** 2 - 2 * x0
    p = E * (x0 ** 2 + alpha ** 2) - alpha * ell
    b = (ell - alpha * E) ** 2 + q

    radial_second_derivative = (4 * E * p + 8 * E ** 2 * x0 ** 2 - 2 * (x0 ** 2 + b) - 8 * x0 * (x0 - 1) - 2 * delta)

    #checking the physical validity of the spherical orbit constants
    residuals = spherical_orbit_equations([E, ell, q])

    if not np.all(np.isfinite([E, ell, q])):
        raise ValueError("The spherical orbit constants are not finite.")

    if not np.allclose(residuals, 0, rtol=0, atol=1e-8):
        raise ValueError("The spherical Kerr orbit solution is not accurate enough.")

    if q < -1e-8:
        raise ValueError("The spherical orbit has an invalid Carter constant.")

    if direction_sign * ell < 0:
        raise ValueError("The spherical orbit direction is incompatible with the selected direction.")

    #displaying the spherical orbit constants
    if show:
        print(f"Specific Energy: {E}")
        print(f"Dimensionless Angular Momentum: {ell}")
        print(f"Dimensionless Carter Constant: {q}")
        print(f"Radial Stability Indicator: {radial_second_derivative}")

    return E, ell, q, radial_second_derivative

def non_equatorial_orbital_angular_velocity_conserved_Lz(bh_mass, a_star, direction, ell, distance_array, theta_array, phi_array, show) -> np.ndarray | None:
    """
    Receives the black hole's mass, dimensionless spin parameter, orbital direction,
    dimensionless axial angular momentum, radial, polar, and azimuthal coordinate arrays,
    and display option, then calculates and returns the coordinate orbital angular
    velocity along a prescribed non-equatorial path around a Kerr black hole,
    assuming conserved axial angular momentum.

    Args:
        bh_mass (int): The black hole's mass in kilograms.
        a_star (float): The black hole's dimensionless spin parameter.
        direction (str): The orbital direction ('prograde' or 'retrograde').
        ell (float): The dimensionless conserved axial angular momentum.
        distance_array (np.ndarray): The radial coordinates in meters.
        theta_array (np.ndarray): The polar coordinates in radians.
        phi_array (np.ndarray): The azimuthal coordinates in radians.
        show (bool): Determines whether the calculated angular velocity is displayed.

    Returns:
        np.ndarray | None: The coordinate orbital angular velocity array in radians
                           per second. Returns None if no valid solution can be calculated.
    """

    #converting inputs to numpy arrays
    distance_array = np.asarray(distance_array, dtype=float)
    theta_array = np.asarray(theta_array, dtype=float)
    phi_array = np.unwrap(np.asarray(phi_array, dtype=float))

    #validating inputs
    if direction not in ("prograde", "retrograde"):
        return None

    if not np.isfinite(float(bh_mass)) or bh_mass <= 0 or not np.isfinite(a_star) or abs(a_star) > 1 or not np.isfinite(ell):
        return None

    if distance_array.ndim != 1 or theta_array.ndim != 1 or phi_array.ndim != 1:
        return None

    if len(distance_array) < 2 or len(distance_array) != len(theta_array) or len(theta_array) != len(phi_array):
        return None

    if not np.all(np.isfinite(distance_array)) or not np.all(np.isfinite(theta_array)) or not np.all(np.isfinite(phi_array)):
        return None

    if np.any(distance_array <= 0) or np.any(theta_array <= 0) or np.any(theta_array >= np.pi):
        return None

    #checking the azimuthal coordinate
    phi_difference = np.diff(phi_array)

    if not (np.all(phi_difference > 0) or np.all(phi_difference < 0)):
        return None

    #calculating the kerr spin parameter
    a = a_star * gravitational_radius(bh_mass)

    #checking the event horizon
    event_horizon = gravitational_radius(bh_mass) + np.sqrt(gravitational_radius(bh_mass) ** 2 - a ** 2)

    if np.any(distance_array <= event_horizon):
        return None

    #calculating the kerr metric parameters
    sigma = distance_array ** 2 + a ** 2 * np.cos(theta_array) ** 2
    delta = distance_array ** 2 - 2 * gravitational_radius(bh_mass) * distance_array + a ** 2
    A_metric = (distance_array ** 2 + a ** 2) ** 2 - a ** 2 * delta * np.sin(theta_array) ** 2

    #calculating the kerr metric components
    g_tt = -(1 - (2 * gravitational_radius(bh_mass) * distance_array / sigma))
    g_t_phi = -2 * gravitational_radius(bh_mass) * a * distance_array * np.sin(theta_array) ** 2 / sigma
    g_phi_phi = A_metric * np.sin(theta_array) ** 2 / sigma

    #calculating the polar path derivative
    theta_phi_gradient = np.gradient(theta_array, phi_array)

    #initializing the angular velocity array
    omega = np.full_like(distance_array, np.nan, dtype=float)

    #converting dimensionless angular momentum to geometric units
    L_z = float(ell) * gravitational_radius(bh_mass)

    #calculating angular velocity at each path point
    for i in range(len(distance_array)):

        #checking the coordinate singularity at the rotation axis
        if abs(np.sin(theta_array[i])) < 1e-12:
            continue

        #calculating the zamo angular velocity in geometric units
        omega_zamo = 2 * gravitational_radius(bh_mass) * a * distance_array[i] / A_metric[i]

        #including the polar component in the four-velocity norm
        effective_g_phi_phi = g_phi_phi[i] + sigma[i] * theta_phi_gradient[i] ** 2

        #handling zero axial angular momentum
        if abs(ell) <= 1e-12:
            selected_root = omega_zamo
            four_velocity_norm = g_tt[i] + 2 * g_t_phi[i] * selected_root + effective_g_phi_phi * selected_root ** 2

            if not np.isfinite(four_velocity_norm) or four_velocity_norm >= 0:
                continue

        else:
            #constructing the quadratic equation
            coefficient_A = L_z ** 2 * effective_g_phi_phi + g_phi_phi[i] ** 2
            coefficient_B = 2 * L_z ** 2 * g_t_phi[i] + 2 * g_t_phi[i] * g_phi_phi[i]
            coefficient_C = L_z ** 2 * g_tt[i] + g_t_phi[i] ** 2

            #checking the quadratic coefficients
            if not np.all(np.isfinite([coefficient_A, coefficient_B, coefficient_C])) or coefficient_A <= 0:
                continue

            #solving the quadratic equation
            roots = np.roots([coefficient_A, coefficient_B, coefficient_C])

            #selecting real roots
            real_roots = roots[np.abs(roots.imag) <= 1e-12 / gravitational_radius(bh_mass)].real
            valid_roots = []

            for root in real_roots:

                #calculating the four-velocity norm
                four_velocity_norm = g_tt[i] + 2 * g_t_phi[i] * root + effective_g_phi_phi * root ** 2

                #checking the timelike condition
                if not np.isfinite(four_velocity_norm) or four_velocity_norm >= 0:
                    continue

                #reconstructing the temporal four-velocity component
                denominator = g_t_phi[i] + g_phi_phi[i] * root

                if not np.isfinite(denominator) or abs(denominator) <= 1e-14 * gravitational_radius(bh_mass):
                    continue

                u_time = L_z / denominator

                #checking future-directed motion
                if not np.isfinite(u_time) or u_time <= 0:
                    continue

                #checking the orbital direction relative to zamo
                if direction == "prograde" and root <= omega_zamo:
                    continue

                if direction == "retrograde" and root >= omega_zamo:
                    continue

                valid_roots.append(root)

            #checking whether a valid solution exists
            if not valid_roots:
                continue

            #selecting a continuous solution
            if len(valid_roots) == 1:
                selected_root = valid_roots[0]

            elif i > 0 and np.isfinite(omega[i - 1]):
                selected_root = min(valid_roots, key=lambda root: abs(root - omega[i - 1] / c))

            else:
                continue

        #converting angular velocity to si units
        omega[i] = selected_root * c

    #checking invalid points
    invalid_indices = np.flatnonzero(~np.isfinite(omega))

    if show:
        print(Fore.LIGHTGREEN_EX + "Conserved Angular Momentum Model" + Fore.RESET)
        print(Fore.LIGHTBLUE_EX + f"Dimensionless Axial Angular Momentum: {ell:,.9e}" + Fore.RESET)
        print(Fore.LIGHTGREEN_EX + f"Valid Points: {len(omega) - len(invalid_indices)}" + Fore.RESET)
        print(Fore.LIGHTRED_EX + f"Invalid Points: {len(invalid_indices)}" + Fore.RESET)

    #checking whether any valid result exists
    if not np.any(np.isfinite(omega)):
        if show:
            print(Fore.LIGHTRED_EX + "Error: No valid angular velocity could be calculated." + Fore.RESET)
        return None

    #calculating average angular velocity
    average_omega = np.nanmean(omega)

    if show:
        print(Fore.LIGHTGREEN_EX + f"Average Orbital Angular Velocity: " + Fore.LIGHTBLUE_EX + f"{average_omega:,.6f} rad/s" + Fore.RESET)

    return omega

#orbital period calculator
def orbital_period(orbital_angular_velocity, phi_array, show) -> float:
    """
    Receives the orbital angular velocity, azimuthal angle array, and display option,
    then calculates, prints, and returns the orbital period.

    Args:
        orbital_angular_velocity (float or numpy.ndarray): The orbital angular velocity
            in radians per second.
        phi_array (numpy.ndarray): The azimuthal angle values in radians, used
            to calculate the full orbital period when angular velocity is an array.
        show (bool): Determines whether the orbital period is displayed.

    Returns:
        float: The orbital period in seconds. For a scalar angular velocity,
            calculates the period using 2π / |Ω|. For an array of angular
            velocities, calculates the full azimuthal revolution period
            using numerical integration.
    """
    if not isinstance(orbital_angular_velocity, np.ndarray):
        orbital_period = (2 * np.pi) / abs(orbital_angular_velocity)
    else:
        orbital_period = np.trapezoid(1 / np.abs(orbital_angular_velocity), phi_array)

    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Orbital Period: {Fore.LIGHTBLUE_EX} {orbital_period:,.6f} Second/s" + Fore.RESET)

    return orbital_period

#orbital frequency calculator
def orbital_frequensy(orbital_angular_velocity, phi_array, show) -> float:
    """
    Receives the orbital angular velocity, azimuthal angle array, and display option,
    then calculates, prints, and returns the orbital frequency.

    Args:
        orbital_angular_velocity (float or numpy.ndarray): The orbital angular velocity
            in radians per second.
        phi_array (numpy.ndarray): The azimuthal angle values in radians, used
            to calculate the full orbital frequency when angular velocity is an array.
        show (bool): Determines whether the orbital frequency is displayed.

    Returns:
        float: The orbital frequency in revolutions per second. For a scalar angular
            velocity, calculates the frequency using |Ω| / (2π). For an array of
            angular velocities, calculates the full azimuthal revolution frequency
            using the reciprocal of numerical integration.
    """
    if not isinstance(orbital_angular_velocity, np.ndarray):
        orbital_frequensy = abs(orbital_angular_velocity) / (2 * np.pi)
    else:
        orbital_frequensy = 1 / (np.trapezoid(1 / np.abs(orbital_angular_velocity), phi_array))

    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Rotation rate around the Black Hole about: {Fore.LIGHTBLUE_EX} {orbital_frequensy:,.6f} Times per Second!" + Fore.RESET)
    return orbital_frequensy

#coordinate orbital velocity calculator
def coordinate_orbital_velocity(orbital_angular_velocity, distance, show) -> float:
    """
    Receives the orbital angular velocity, orbital distance, and display option,
    then calculates, prints, and returns the coordinate orbital velocity
    as measured by a distant observer.

    Args:
        orbital_angular_velocity (float or numpy.ndarray): The orbital angular
            velocity in radians per second.
        distance (float): The orbital distance from the black hole's center in meters.
        show (bool): Determines whether the coordinate orbital velocity is displayed.

    Returns:
        float: The coordinate orbital velocity in meters per second. If an array
            of angular velocities is provided, returns the average coordinate
            orbital velocity.
    """
    v_coordinate = np.abs(orbital_angular_velocity) * distance

    v_coordinate = np.nanmean(v_coordinate) if isinstance(v_coordinate, np.ndarray) else v_coordinate

    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Orbital Velocity (as seen by Distant Observer): {Fore.LIGHTBLUE_EX} {v_coordinate:,.6f} Meter/s per Second!" + Fore.RESET)
        print(Fore.LIGHTBLACK_EX + f"{speed_unit_manager(v_coordinate)}!" + Fore.RESET)
    return v_coordinate

#local orbital velocity calculators
def equatorial_local_orbital_velocity(a_star, event_horizon_radius, orbital_angular_velocity, frame_dragging_angular_velocity, distance, gravitational_radius, show) -> float:
    """
    Receives the black hole's dimensionless spin parameter, event horizon radius,
    orbital angular velocity, frame-dragging angular velocity, orbital distance,
    gravitational radius, and display option,
    then calculates, prints, and returns the local orbital velocity.

    Args:
        a_star (float): The black hole's dimensionless spin parameter.
        event_horizon_radius (float): The event horizon radius in meters.
        orbital_angular_velocity (float): The orbital angular velocity in radians per second.
        frame_dragging_angular_velocity (float): The frame-dragging angular velocity in radians per second.
        distance (float): The orbital distance from the black hole's center in meters.
        gravitational_radius (float): The black hole's gravitational radius in meters.
        show (bool): Determines whether the local orbital velocity is displayed.

    Returns:
        float: The local orbital velocity in meters-per-second.
    """
    if distance - event_horizon_radius == 0:
        print(Fore.RED + f"there is NO Real Orbital Velocity at the Edge of the Event Horizon!!!" + Fore.RESET)
        return 0
    else:
        dimensionless_radius = distance / gravitational_radius
        if a_star == 0:
            v_local = c * np.sqrt(1 / (dimensionless_radius - 2))  
        else:
            #Ω*
            omega_rel = orbital_angular_velocity - frame_dragging_angular_velocity
            #Δ*
            delta_star = (dimensionless_radius ** 2) - (2 * dimensionless_radius) + (a_star ** 2)
            #Σ*
            sigma_star = dimensionless_radius ** 2
            #A*
            A_metric_star = ((((dimensionless_radius ** 2) + (a_star ** 2)) ** 2) - ((a_star ** 2) * (delta_star)))
            #α*
            lapse_function = np.sqrt((delta_star * sigma_star) / A_metric_star)
            #gΦΦ*
            g_phiphi_star = A_metric_star / sigma_star

            v_local = abs(((omega_rel) * (gravitational_radius) * np.sqrt(g_phiphi_star)) / (lapse_function))

        if show == True:
            print(Fore.LIGHTGREEN_EX + f"Local Orbital Velocity: {Fore.LIGHTBLUE_EX} {v_local:,.6f} Meter/s per Second!" + Fore.RESET)
            print(Fore.LIGHTBLACK_EX + f"{speed_unit_manager(v_local)}!" + Fore.RESET)

        return v_local

def non_equatorial_local_orbital_velocity(a_star, event_horizon_radius, orbital_angular_velocity, frame_dragging_angular_velocity, distance_array, theta_array, phi_array, gravitational_radius, show) -> float | None:
    """
    Receives the black hole's dimensionless spin parameter, event horizon radius,
    orbital angular velocity, frame-dragging angular velocity, orbital distance array,
    polar angle array, azimuthal angle array, gravitational radius, and display option,
    then calculates, prints, and returns the average local orbital velocity along a
    prescribed non-equatorial circular path around a Kerr black hole.

    Args:
        a_star (float): The black hole's dimensionless spin parameter.
        event_horizon_radius (float): The event horizon radius in meters.
        orbital_angular_velocity (numpy.ndarray): The orbital angular velocity along the path in radians per second.
        frame_dragging_angular_velocity (numpy.ndarray): The frame-dragging angular velocity along the path in radians per second.
        distance_array (numpy.ndarray): The radial coordinates of the object's path in meters.
        theta_array (numpy.ndarray): The polar coordinates of the object's path in radians.
        phi_array (numpy.ndarray): The azimuthal coordinates of the object's path in radians.
        gravitational_radius (float): The gravitational radius of the black hole in meters.
        show (bool): Determines whether the calculated velocity is displayed.

    Returns:
        float | None: The average local orbital velocity along the path
                     in meters per second, or None if no valid velocity
                     could be calculated.
    """

    #converting inputs to numpy arrays
    distance_array = np.asarray(distance_array, dtype=float)
    theta_array = np.asarray(theta_array, dtype=float)
    phi_array = np.unwrap(np.asarray(phi_array, dtype=float))
    orbital_angular_velocity = np.asarray(orbital_angular_velocity, dtype=float)
    frame_dragging_angular_velocity = np.asarray(frame_dragging_angular_velocity, dtype=float)

    #calculating the dimensionless radius
    dimensionless_radius = distance_array / gravitational_radius

    #calculating Σ*
    sigma_star = (dimensionless_radius ** 2) + (a_star ** 2) * (np.cos(theta_array) ** 2)

    #calculating Δ*
    delta_star = (dimensionless_radius ** 2) - (2 * dimensionless_radius) + (a_star ** 2)

    #calculating the Kerr metric parameter A*
    A_metric_star = ((dimensionless_radius ** 2 + a_star ** 2) ** 2) - (a_star ** 2 * delta_star * np.sin(theta_array) ** 2)

    #calculating the metric components
    g_phiphi_star = (A_metric_star * np.sin(theta_array) ** 2) / sigma_star

    #calculating the lapse function
    lapse_function = np.sqrt((delta_star * sigma_star) / A_metric_star)

    #calculating the polar path derivative
    theta_phi_gradient = np.gradient(theta_array, phi_array)

    #calculating the azimuthal velocity relative to ZAMO
    omega_relative = orbital_angular_velocity - frame_dragging_angular_velocity

    #calculating the azimuthal velocity component
    v_phi = g_phiphi_star * ((omega_relative * gravitational_radius) / c) ** 2

    #calculating the polar velocity component
    v_theta = sigma_star * ((orbital_angular_velocity * gravitational_radius / c) * theta_phi_gradient) ** 2

    #initializing the local orbital velocity array
    v_local = np.full_like(distance_array, np.nan, dtype=float)

    #checking valid positions outside the event horizon
    valid_positions = (distance_array > event_horizon_radius) & (delta_star > 0) & (lapse_function > 0)

    #calculating the local orbital velocity
    v_local[valid_positions] = c * np.sqrt(v_phi[valid_positions] + v_theta[valid_positions]) / lapse_function[valid_positions]

    #calculating the average local orbital velocity
    if np.any(np.isfinite(v_local)):
        average_v_local = np.nanmean(v_local)
    else:
        print(Fore.LIGHTRED_EX + "Error: No valid local orbital velocity could be calculated." + Fore.RESET)
        return None

    if show == True:
        print(Fore.LIGHTGREEN_EX + f"Average Local Orbital Velocity: {Fore.LIGHTBLUE_EX} {average_v_local:,.6f} Meter/s per second" + Fore.RESET)
        print(Fore.LIGHTBLACK_EX + f"{speed_unit_manager(average_v_local)}!" + Fore.RESET)

    return average_v_local


#time
def time_dilation(bh_type, bh_mass, a_star, xp_type, direction, distance, proper_time, theta, show) -> float | bool: 
    """
    Calculates the time dilation experienced by stationary or orbiting objects
    near Schwarzschild and Kerr black holes, based on the black hole's mass,
    spin parameter, and the object's position and motion.

    Supports stationary observers and circularly orbiting objects, using
    the Schwarzschild and Kerr spacetime metrics.

    Args:
        bh_type (str): The black hole type. Accepts 'schw' or '1'
                    for a Schwarzschild black hole, and 'kerr' or '2'
                    for a Kerr black hole.

        bh_mass (float): The black hole's mass in kilograms.

        a_star (float): The dimensionless spin parameter of the black hole.

        xp_type (str): The object's experience type. Accepts '1' for
                    a stationary object and '2' for an orbiting object.

        direction (str): The orbital direction ('prograde' or 'retrograde')
                        for circular orbits around Kerr black holes.

        distance (float): The object's Boyer-Lindquist radial coordinate
                        in meters.

        proper_time (tuple): A tuple containing the proper time experienced
                            by the object and its corresponding time unit.

        theta (float): The object's polar angle in radians.

        show (bool): Determines whether the calculated time dilation results
                    are displayed.

    Returns:
        float: The elapsed coordinate time measured by a distant observer,
            expressed in the same time unit as the input proper time.

        bool: False if the selected position or configuration is invalid.
    """
    print(Fore.LIGHTMAGENTA_EX + f"Object's Time Dilation:", end="\n")
    print(Fore.RED + "----------------------------------------" + Fore.RESET)
    #schwarschild black hole and stationary
    if bh_type in ["schw", "1"] and xp_type == "1":
        universe_time = proper_time[0] / (np.sqrt(1 - (2 * gravitational_constant * bh_mass) / (distance * c2)))

        if show:
            print(Fore.LIGHTGREEN_EX + f"If the object spend {Fore.LIGHTBLUE_EX} {proper_time[0]:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} near this Schwarzshild Black Hole while it's Stationary, then about {Fore.LIGHTBLUE_EX} {universe_time:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} will pass in the universe!", end="\n")
            print(Fore.LIGHTCYAN_EX + f"so it'll Time Travel about {Fore.LIGHTBLUE_EX} {universe_time - proper_time[0]:,.3f} {time_type_list[proper_time[1]]}" + Fore.RESET)           
    #schwarschild black hole and orbiting
    elif bh_type in ["schw", "1"] and xp_type == "2":
        universe_time = proper_time[0] / (np.sqrt(1 - (3 * gravitational_constant * bh_mass) / (distance * c2)))
        if show:
            print(Fore.LIGHTGREEN_EX + f"If the object spend {Fore.LIGHTBLUE_EX} {proper_time[0]:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} near this Schwarzschild Black Hole while it's orbiting, then about {Fore.LIGHTBLUE_EX} {universe_time:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} will pass in the universe!", end="\n")
            print(Fore.LIGHTCYAN_EX + f"so it'll Time Travel about {Fore.LIGHTBLUE_EX} {universe_time - proper_time[0]:,.3f} {time_type_list[proper_time[1]]}" + Fore.RESET)
    
    #kerr black hole and stationary
    elif bh_type in ["kerr", "2"] and xp_type == "1":
        rho = (distance * c2) / (gravitational_constant * bh_mass)
        if distance >= outer_ergosphere_radius(bh_mass, a_star, theta, False):
            universe_time = proper_time[0] / (np.sqrt(1 - (2 * rho) / ((rho ** 2) + (a_star ** 2) * (np.cos(theta)) ** 2) ))

            if show:
                print(Fore.LIGHTGREEN_EX + f"If the object spend {Fore.LIGHTBLUE_EX} {proper_time[0]:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} near this Kerr Black Hole while it's Stationary, then about {Fore.LIGHTBLUE_EX} {universe_time:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} will pass in the universe!", end="\n")
                print(Fore.LIGHTCYAN_EX + f"so it'll Time Travel about {Fore.LIGHTBLUE_EX} {universe_time - proper_time[0]:,.3f} {time_type_list[proper_time[1]]}" + Fore.RESET)   
        else:
            return False

    #kerr black hole and orbiting
    elif bh_type in ["schw", "2"] and xp_type == "2":
        #calculating dimensionless_radius
        #r*
        dimensionless_radius = distance / gravitational_radius(bh_mass)

        #calculating kerr metric parameters(dimensionless)

        #Σ*
        sigma_star = (dimensionless_radius ** 2) + ((a_star ** 2) * (np.cos(theta) ** 2))

        #calculating kerr metric components

        #gtt
        time_component = -(1 - ((2 * dimensionless_radius) / sigma_star))

        #gtΦ*
        time_azimuthal_component = -(((2 * a_star) * (dimensionless_radius) * (np.sin(theta) ** 2)) / (sigma_star))

        #gΦΦ*
        azimuthal_azimuthal_component = (np.sin(theta) ** 2) * ((dimensionless_radius ** 2) + (a_star ** 2) + (((2 * (a_star ** 2)) * (dimensionless_radius) * (np.sin(theta) ** 2)) / (sigma_star)))

        #Ω*
        omega_star = equatorial_orbital_angular_velocity(bh_mass, a_star, distance, direction, False) * ((gravitational_constant * bh_mass) / c3)

        ##calculating time dilation 
        try:
            universe_time = proper_time[0] / np.sqrt(-((time_component) + (2 * time_azimuthal_component * omega_star) + (azimuthal_azimuthal_component * (omega_star ** 2))))
        except ValueError or ZeroDivisionError:
            print(Fore.RED + "This Orbit Is Not Physically Possible. No Timelike Circular Path Exists in This Region!" + Fore.RESET)
            return False

        if show:
            print(Fore.LIGHTGREEN_EX + f"If the object spend {Fore.LIGHTBLUE_EX} {proper_time[0]:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} near this Kerr Black Hole while it's orbiting {direction.capitalize()}, then about {Fore.LIGHTBLUE_EX} {universe_time:,.3f} {time_type_list[proper_time[1]]} {Fore.LIGHTGREEN_EX} will pass in the universe!", end="\n")
            print(Fore.LIGHTCYAN_EX + f"so it'll Time Travel about {Fore.LIGHTBLUE_EX} {universe_time - proper_time[0]:,.3f} {time_type_list[proper_time[1]]}" + Fore.RESET)

            return False

    return universe_time

#statistics saver
def statistics(fieldname, value) -> None:
    """
    Receives a field name and its corresponding value,
    then updates the black hole's statistics and saves them to a CSV file.

    Args:
        fieldname (str): The name of the statistics field to be updated.
        value: The value to be assigned to the specified field.

    Returns:
        None: This function does not return a value.
    """
    global bh_data, fieldnames
    # file_exists = os.path.exists(f"{bh_name}.csv")

    # if file_exists:
    #     with open(f"{bh_name}.csv", "r") as bh_read:
    #         reader = csv.DictReader(bh_read)
    #         bh_data.extend(reader)
    #         fieldnames.extend(field for field in reader.fieldnames if field not in fieldnames) if reader.fieldnames else None

    if not fieldname in fieldnames:
        fieldnames.append(fieldname)

    bh_data[0][fieldname] = value
    
    with open(f"{bh_name}.csv", "w", newline='') as bh_write:
        saver = csv.DictWriter(bh_write, fieldnames=fieldnames)
        saver.writeheader()
        saver.writerows(bh_data)
        # bh_data = [{}]

#calling the engine
if __name__ == "__main__":
    try:
        main()
    except EOFError:
        pass