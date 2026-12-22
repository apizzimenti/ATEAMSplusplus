
#include <vector>
#include <fstream>
#include <sstream>

#include <map>

// Read in the sample filtrations.
std::vector<std::vector<int>> filtrationData(int size, int SCALE, int DIMENSION, int TRIALS) {
	std::vector<std::vector<int>> filtrations(TRIALS);
	int t = 0;

	std::ifstream filtrationData(std::format("./performance/precomputed/filtrations/{}.{}.csv", SCALE, DIMENSION));
	std::string token;
	std::string line;

	while (std::getline(filtrationData,line) && t < TRIALS) {
		std::vector<int> filtration(size);
		std::stringstream ll(line);
		int l = 0;

		while (std::getline(ll, token, ',')) {
			filtration[l] = std::stoi(token);
			l++;
		}

		filtrations[t] = filtration;
		t++;
	}

	return filtrations;
}

bool shouldQuit(int SCALE, int DIMENSION) {
	if (DIMENSION == 6 && SCALE > 11) return true;
	if (DIMENSION == 4 && SCALE > 45) return true;
	if (DIMENSION == 3 && SCALE > 256) return true;

	return false;
}
