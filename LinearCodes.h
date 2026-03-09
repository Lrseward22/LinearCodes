#include <vector>
#include <unordered_map>
#include <random>
#include <cassert>

using Word = std::vector<uint8_t>;

namespace helper {
    std::mt19937 gen;
    std::bernoulli_distribution dist(0.5);

    int getRandomEntry() {
        return dist(gen);
    }

    struct CosetLeader {
        Word word;
        int weight;
    } typedef CosetLeader;

    // Simple hash to allow for a hash map
    struct WordHash {
        std::size_t operator()(const Word& w) const noexcept {
            std::size_t h = 0;
            for (auto b : w)
                h ^= std::hash<uint8_t>{}(b) + 0x9e3779b9 + (h << 6) + (h >> 2);
            return h;
        }
    };

    // Comparator for word vectors
    struct WordEqual {
        bool operator()(const Word& a, const Word& b) const noexcept {
            return a == b;
        }
    };
}


class LinearCode {
    const unsigned int n;
    const unsigned int k;
    unsigned int weight;
    Word SGM;
    Word PCM;
    std::unordered_map<Word, helper::CosetLeader, helper::WordHash, helper::WordEqual> cosetLeaders;

    void formSGM() {
        // n columns and k rows
        // Form Identity matrix in standard generator matrix
        for (int i = 0; i < k; i++)
            SGM[i*n + i] = 1;

        // Determine P matrix in standard generator matrix
        for (int i = 0; i < k; i++)
            for (int j = k; j < n; j++)
                SGM[i*n + j] = helper::getRandomEntry();
    }

    void reformSGM() {
        // Redetermine P matrix in standard generator matrix
        for (int i = 0; i < k; i++)
            for (int j = k; j < n; j++)
                SGM[i*n + j] = helper::getRandomEntry();
    }

    void formPCM() {
        // n-k columns and n rows
        // Copies the P matrix from standard generator matrix
        for (int i = 0; i < k; i++)
            for (int j = 0; j < n-k; j++)
                PCM[i*(n-k) + j] = SGM[i*n + (j+k)];

        // Adjoins identity matrix to bottom of P matrix
        for (int i = 0; i < n-k; i++)
            PCM[(i+k)*(n-k) + i] = 1;
    }

    Word buildCodeWord(const Word& msg) {
        // Multiply k bit msg by the generator matrix
        Word codeWord(n, 0);
        for (int i = 0; i < k; i++)
            if (msg[i])
                for (int j = 0; j < n; j++)
                    codeWord[j] ^= SGM[i*n + j];
        // returns the n bit code word
        return codeWord;
    }

    Word maskToWord(int mask, int t) {
        // Convert a mask into a vector
        Word msg(t, 0);
        for (int i = 0; i < t; i++)
            msg[i] = (mask >> i) & 1;
        return msg;
    }

    int weightOfWord(const Word& word) {
        // determine nonzero entries in the word
        int w = 0;
        for (int bit : word)
            w += bit;
        return w;
    }

    void determineWeight() {
        int min_weight = n;

        // For each valid code word determine the weight
        for (int mask = 1; mask < (1 << k); mask++) {
            // Change mask to vector form message
            Word msg = maskToWord(mask, k);
            // Build Codeword
            Word codeword = buildCodeWord(msg);
            int w = weightOfWord(codeword);
            if (w < min_weight)
                min_weight = w;
        }

        weight = min_weight;
    }

    // Multiplies a code word by the parity check matrix
    Word computeSyndrome(const Word& codeWord) {
        Word s(n-k, 0);
        for (int i = 0; i < n-k; i++)
            for (int j = 0; j < n; j++)
                s[i] ^= (PCM[i + j*(n-k)] & codeWord[j]);
        return s;
    }

    void buildCosetLeaders() {
        // Weight of 0 words coset leader is just 0 vector
        cosetLeaders[Word(n-k, 0)] = {Word(n, 0), 0};

        int t = (weight - 1) / 2;

        // Generate words of minimum weight
        // 0 is already accounted for
        for (int w = 1; w <= t; w++) {
            std::vector<int> positions(w);
            for (int i = 0; i < w; i++)
                positions[i] = i;

            while (true) {
                // Generate a words of weight w
                Word pattern(n, 0);
                for (int pos : positions)
                    pattern[pos] = 1;

                // Determine syndrome of generated word
                Word syndrome = computeSyndrome(pattern);
                helper::CosetLeader cl = {pattern, w};

                // If syndrome not found, word must be coset leader
                if (cosetLeaders.find(syndrome) == cosetLeaders.end())
                    cosetLeaders[syndrome] = cl;

                // Find next position to change at same weight
                int i = w - 1;
                while (i >= 0 && positions[i] == n - w + i)
                    i--;

                // Done with this weight. Move on
                if (i < 0) break;

                // Actually change position vector so pattern is
                // different next iteration
                positions[i]++;
                for (int j = i + 1; j < w; j++)
                    positions[j] = positions[j-1] + 1;
            }
        }
    }

public:
    LinearCode(unsigned int n, unsigned int k) 
        : n(n), k(k), SGM(k * n, 0), PCM(n*(n-k), 0) {
        assert(k <= n);
        formSGM();
        determineWeight();
        while (weight <= 2 || n-k <= 2) {
            reformSGM();
            determineWeight();
        }
        formPCM();
        buildCosetLeaders();
    }

    Word getSGM() { return SGM; }

    Word getPCM() { return PCM; }

    Word encode(Word& msg) {
        // Get code word for given message
        assert(msg.size() == k);
        return buildCodeWord(msg);
    }

    Word decode(const Word& codeWord) {
        assert(codeWord.size() == n);
        // Correct code word if needed
        Word fixed = correct(codeWord);
        // Take the first k bits of fixed code word
        Word msg(k, 0);
        for (int i = 0; i < k; i++)
            msg[i] = fixed[i];
        return msg;
    }

    Word correct(const Word& codeWord) {
        assert(codeWord.size() == n);
        // Compute syndrome and get associated coset leader
        Word syndrome = computeSyndrome(codeWord);
        Word cl = cosetLeaders[syndrome].word;
        // Assume intended word is codeWord - cl
        Word fixedWord(n, 0);
        for (int i = 0; i < n; i++) {
            fixedWord[i] = codeWord[i] ^ cl[i];
        }
        return fixedWord;
    }

    bool detect(const Word& codeWord) {
        // If syndrome is not 0 vector, error detected
        assert(codeWord.size() == n);
        return computeSyndrome(codeWord) == Word(n-k, 0);
    }
};
