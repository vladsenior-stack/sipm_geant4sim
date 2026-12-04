#include "PhMattConfig.hh"

#include <cctype>
#include <charconv>
#include <stdexcept>


MaterialConfig MaterialConfigFromString(const std::string& str) {
    if (str == "NaI") return NaI;
    if (str == "CeBr") return CeBr;
    if(str == "LYSO") return LYSO;

    return CustomMaterial; // Default or error value
}

IonConfig IonConfigFromString(const std::string& str) {
    if (str == "K40") return K40;
    if (str == "Cs137") return Cs137;
    // Add more as needed
    return K40; // Default or error value
}


void DumpConfigToFile(const std::string& source, const std::string& destination)
{
    std::filesystem::copy_file(source, destination,
                               std::filesystem::copy_options::overwrite_existing);
}

std::string CreateNextRunDirectory(const SimFlags& flags)
{
    namespace fs = std::filesystem;
    const bool local = flags.runMode == "local";
    const fs::path outputPath = local ? flags.outputPathLocal : flags.outputPathNAF;
    const std::string prefix = local ? "local_" : "naf_";
    fs::create_directories(outputPath);

    unsigned int lastRun = 0;
    for (const auto& entry : fs::directory_iterator(outputPath))
    {
        const std::string name = entry.path().filename().string();
        if (name.rfind(prefix, 0) != 0) continue;
        unsigned int number = 0;
        const char* end = name.data() + name.size();
        const auto parsed = std::from_chars(name.data() + prefix.size(), end, number);
        if (parsed.ec == std::errc{} && parsed.ptr == end)
            lastRun = std::max(lastRun, number);
    }

    for (unsigned int number = lastRun + 1; number != 0; ++number)
    {
        std::ostringstream name;
        name << prefix << std::setw(4) << std::setfill('0') << number;
        const fs::path candidate = outputPath / name.str();
        if (fs::create_directory(candidate))
        {
            std::cout << "Creating run directory " << candidate.string() << std::endl;
            return candidate.string();
        }
    }
    throw std::runtime_error("No available run directory under " + outputPath.string());
}

void LoadSimFlagsFromFile(const std::string& filename, SimFlags& flags)
{
    std::cout << "Loading flags from file: " << filename << std::endl;
    std::ifstream infile(filename);
    if (!infile) throw std::runtime_error("Cannot read simulation flags: " + filename);
    std::string line;
    while (std::getline(infile, line)) {
        // Remove whitespace
        line.erase(std::remove_if(line.begin(), line.end(), [](unsigned char c) { return std::isspace(c); }), line.end());
        if (line.empty() || line[0] == '#') continue; // skip comments/empty lines
        auto pos = line.find('=');
        if (pos == std::string::npos) continue;
        std::string key = line.substr(0, pos);
        std::string value = line.substr(pos + 1);

        if (key == "preDefinedGeometryFlag") flags.preDefinedGeometryFlag = value;
        else if (key == "sourceGeometryFlag") flags.sourceGeometryFlag = value;
        else if (key == "kranosMultiplicity") flags.kranosMultiplicity = std::stoi(value);
        else if (key == "detectorXOffset") flags.detectorXOffset = std::stod(value);
        else if (key == "detectorYOffset") flags.detectorYOffset = std::stod(value);
        else if (key == "detectorZOffset") flags.detectorZOffset = std::stod(value);
        else if (key == "scintillatorGeometry") flags.scintillatorGeometry = value;
        else if (key == "scintillatorLateralSize") flags.scintillatorLateralSize = std::stod(value);
        else if (key == "scintillatorDepthSize") flags.scintillatorDepthSize = std::stod(value);
        else if (key == "scattererDepthSize" || key == "scaterrerDepthSize") flags.scattererDepthSize = std::stod(value);
        else if (key == "comptonCameraRelDist") flags.comptonCameraRelDist = std::stod(value);
        else if (key == "delayTime") flags.delayTime = std::stod(value);
        else if (key == "shapingTimeSlow") flags.shapingTimeSlow = std::stod(value);
        else if (key == "shapingTimeFast") flags.shapingTimeFast = std::stod(value);
        else if (key == "shapingOrder") flags.shapingOrder = std::stoi(value);
        else if (key == "triggerThreshold") flags.triggerThreshold = std::stoi(value);
        else if (key == "internalGain") flags.internalGain = std::stod(value);
        else if (key == "internalGainSigma") flags.internalGainSigma = std::stod(value);
        else if (key == "externalCapacitance") flags.externalCapacitance = std::stod(value);
        else if (key == "electronicNoise") flags.electronicNoise = std::stod(value);
        else if (key == "triggerLogic") flags.triggerLogic = value;
        else if (key == "scintillatorMaterial") flags.scintillatorMaterial = MaterialConfigFromString(value);
        else if (key == "sipmPDE") flags.sipmPDE = std::stod(value);
        else if (key == "pixelSize") flags.pixelSize = std::stod(value);
        else if (key == "maxHitsPerPixel") flags.maxHitsPerPixel = std::stoi(value);
        else if (key == "deadTime") flags.deadTime = std::stod(value);
        else if (key == "xTalkProbability") flags.xTalkProbability = std::stod(value);
        else if (key == "darkCountRate") flags.darkCountRate = std::stod(value);
        else if (key == "outsideMaterial") flags.outsideMaterial = value;
        else if (key == "beamGeometry") flags.beamGeometry = value;
        else if (key == "beamXOffset") flags.beamXOffset = std::stod(value);
        else if (key == "beamYOffset") flags.beamYOffset = std::stod(value);
        else if (key == "beamZOffset") flags.beamZOffset = std::stod(value);
        else if (key == "sourceRadius") flags.sourceRadius = std::stod(value);
        else if (key == "sourceXOffset") flags.sourceXOffset = std::stod(value);
        else if (key == "sourceYOffset") flags.sourceYOffset = std::stod(value);
        else if (key == "sourceZOffset") flags.sourceZOffset = std::stod(value);
        else if (key == "holeRadius") flags.holeRadius = std::stod(value);
        else if (key == "holeXOffset") flags.holeXOffset = std::stod(value);
        else if (key == "holeYOffset") flags.holeYOffset = std::stod(value);
        else if (key == "holeZOffset") flags.holeZOffset = std::stod(value);
        else if (key == "particleCount") flags.particleCount = std::stod(value);
        else if (key == "numEvents") flags.numEvents = std::stoi(value);
        else if (key == "particleType") flags.particleType = value;
        else if (key == "particleMode") flags.particleMode = value;
        else if (key == "particleEnergy") flags.particleEnergy = value;
        else if (key == "particleMomentumX") flags.particleMomentumX = std::stod(value);
        else if (key == "particleMomentumY") flags.particleMomentumY = std::stod(value);
        else if (key == "particleMomentumZ") flags.particleMomentumZ = std::stod(value);
        else if (key == "shaperInfo") flags.shaperInfo = (value == "true");
        else if (key == "aluminiumReflective") flags.aluminiumReflective = (value == "true");
        else if (key == "alluminiumThickness" || key == "aluminiumThickness") flags.alluminiumThickness = std::stod(value);
        else if (key == "EMPhysics") flags.EMPhysics = (value == "true");
        else if (key == "decayPhysics") flags.decayPhysics = (value == "true");
        else if (key == "opticalPhysics") flags.opticalPhysics = (value == "true");
        else if (key == "setGEANT4Cuts") flags.setGEANT4Cuts = (value == "true");
        else if (key == "GEANT4CutValue") flags.GEANT4CutValue = std::stod(value);
        else if (key == "outputPathLocal") flags.outputPathLocal = value;
        else if (key == "outputPathNAF") flags.outputPathNAF = value;
        else if (key == "macroFileLocal") flags.macroFileLocal = value;
        else if (key == "macroFileNAF") flags.macroFileNAF = value;
        else if (key == "numThreadsLocal") flags.numThreadsLocal = std::stoi(value);
        else if (key == "numThreadsNAF") flags.numThreadsNAF = std::stoi(value);
        else if (key == "runMode") flags.runMode = value;

        std::cout << "Loaded flag: " << key << " = " << value << std::endl;
    }
}

int GetRequestCpusFromSubmitFile(const std::string& submitFilePath) {
    std::ifstream infile(submitFilePath);
    std::string line;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        std::string key;
        if (std::getline(iss, key, '=')) {
            if (key.find("request_cpus") != std::string::npos) {
                std::string value;
                if (std::getline(iss, value)) {
                    return std::stoi(value);
                }
            }
        }
    }
    return -1; // Not found
}
