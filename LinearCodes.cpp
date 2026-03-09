#include <iostream>
#include <iomanip>
#include "LinearCodes.h"

void print_matrix(Word& mat, int row, int col) {
    for (int i = 0; i < row; i++) {
        for (int j = 0; j < col; j++)
            std::cout << static_cast<int>(mat[i*col + j]) << " ";
        std::cout << '\n';
    }
}

void print_word(const Word& word, const std::string& label = "") {
    if (!label.empty())
        std::cout << label << ": ";
    std::cout << "[";
    for (size_t i = 0; i < word.size(); i++) {
        std::cout << static_cast<int>(word[i]);
        if (i < word.size() - 1) std::cout << " ";
    }
    std::cout << "]" << std::endl;
}

bool test_encode_decode(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Test 1: Encode/Decode (No Errors) ===" << std::endl;

    // Test a few messages
    std::vector<Word> test_messages = {
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {1, 1, 0, 0},
        {1, 0, 1, 1}
    };

    bool all_passed = true;
    for (auto& msg : test_messages) {
        if (msg.size() != k) continue;

        print_word(msg, "Message");
        Word encoded = lc.encode(msg);
        print_word(encoded, "Encoded");
        Word decoded = lc.decode(encoded);
        print_word(decoded, "Decoded");

        bool passed = (msg == decoded);
        std::cout << "Status: " << (passed ? "PASS" : "FAIL") << std::endl;
        all_passed &= passed;
        std::cout << std::endl;
    }

    return all_passed;
}

bool test_error_detection(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Test 2: Error Detection ===" << std::endl;

    Word msg = {1, 0, 1, 0};
    if (msg.size() != k) {
        msg.resize(k);
        for (int i = 0; i < k; i++) msg[i] = i % 2;
    }

    Word encoded = lc.encode(msg);
    print_word(encoded, "Original codeword");

    // Valid codeword should be detected as valid
    bool valid_detected = lc.detect(encoded);
    std::cout << "Valid codeword detected: " << (valid_detected ? "YES (PASS)" : "NO (FAIL)") << std::endl;

    // Introduce single bit error
    Word corrupted = encoded;
    corrupted[0] ^= 1;  // Flip first bit
    print_word(corrupted, "Corrupted (1 error)");

    bool error_detected = !lc.detect(corrupted);
    std::cout << "Error detected: " << (error_detected ? "YES (PASS)" : "NO (FAIL)") << std::endl;

    return valid_detected && error_detected;
}

bool test_error_correction(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Test 3: Error Correction ===" << std::endl;

    Word msg = {1, 1, 0, 1};
    if (msg.size() != k) {
        msg.resize(k);
        for (int i = 0; i < k; i++) msg[i] = (i * 7) % 2;
    }

    print_word(msg, "Original message");
    Word encoded = lc.encode(msg);
    print_word(encoded, "Encoded");

    // Introduce single bit error
    Word corrupted = encoded;
    corrupted[2] ^= 1;  // Flip bit at position 2
    print_word(corrupted, "Corrupted (error at pos 2)");

    Word corrected = lc.correct(corrupted);
    print_word(corrected, "Corrected");

    Word decoded = lc.decode(corrupted);
    print_word(decoded, "Decoded message");

    bool correction_passed = (corrected == encoded);
    bool decoding_passed = (decoded == msg);

    std::cout << "Correction: " << (correction_passed ? "PASS" : "FAIL") << std::endl;
    std::cout << "Decoding: " << (decoding_passed ? "PASS" : "FAIL") << std::endl;

    return correction_passed && decoding_passed;
}

bool test_multiple_errors(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Test 4: Multiple Errors (Detection Only) ===" << std::endl;

    Word msg = {0, 1, 1, 0};
    if (msg.size() != k) {
        msg.resize(k);
        for (int i = 0; i < k; i++) msg[i] = i % 2;
    }

    Word encoded = lc.encode(msg);
    print_word(encoded, "Original codeword");

    // Introduce two bit errors
    Word corrupted = encoded;
    corrupted[1] ^= 1;
    corrupted[4] ^= 1;
    print_word(corrupted, "Corrupted (2 errors)");

    bool error_detected = !lc.detect(corrupted);
    std::cout << "Multiple errors detected: " << (error_detected ? "YES (PASS)" : "NO (FAIL)") << std::endl;

    // Note: Correction may not work for multiple errors beyond correction capability
    Word corrected = lc.correct(corrupted);
    print_word(corrected, "Attempted correction");
    std::cout << "(Correction may fail for errors beyond capability - this is expected)" << std::endl;

    return error_detected;
}

bool test_all_messages(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Test 5: All Possible Messages ===" << std::endl;

    if (k > 10) {
        std::cout << "Skipping (k too large for exhaustive test)" << std::endl;
        return true;
    }

    int total = 1 << k;
    int passed = 0;

    for (int i = 0; i < total; i++) {
        Word msg(k);
        for (int j = 0; j < k; j++)
            msg[j] = (i >> j) & 1;

        Word encoded = lc.encode(msg);
        Word decoded = lc.decode(encoded);

        if (msg == decoded)
            passed++;
    }

    std::cout << "Passed: " << passed << "/" << total << std::endl;
    bool all_passed = (passed == total);
    std::cout << "Status: " << (all_passed ? "PASS" : "FAIL") << std::endl;

    return all_passed;
}

void verify_orthogonality(LinearCode& lc, int n, int k) {
    std::cout << "\n=== Matrix Verification: G * H^T = 0 ===" << std::endl;

    Word SGM = lc.getSGM();
    Word PCM = lc.getPCM();

    // Compute G * H^T (should be all zeros)
    bool orthogonal = true;
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < n-k; j++) {
            int sum = 0;
            for (int m = 0; m < n; m++) {
                sum ^= (SGM[i*n + m] & PCM[m*(n-k) + j]);
            }
            if (sum != 0) {
                orthogonal = false;
                std::cout << "Non-zero at (" << i << "," << j << "): " << sum << std::endl;
            }
        }
    }

    std::cout << "Orthogonality: " << (orthogonal ? "PASS" : "FAIL") << std::endl;
}

int main() {
    std::cout << "========================================" << std::endl;
    std::cout << "  Linear Code Implementation Tests" << std::endl;
    std::cout << "========================================" << std::endl;

    int n = 7, k = 4;
    std::cout << "\nCreating (" << n << "," << k << ") Linear Code..." << std::endl;
    LinearCode lc(n, k);

    std::cout << "\n--- Generator Matrix (G) ---" << std::endl;
    Word SGM = lc.getSGM();
    print_matrix(SGM, k, n);

    std::cout << "\n--- Parity Check Matrix (H) ---" << std::endl;
    Word PCM = lc.getPCM();
    print_matrix(PCM, n, n-k);

    // Run tests
    verify_orthogonality(lc, n, k);

    bool test1 = test_encode_decode(lc, n, k);
    bool test2 = test_error_detection(lc, n, k);
    bool test3 = test_error_correction(lc, n, k);
    bool test4 = test_multiple_errors(lc, n, k);
    bool test5 = test_all_messages(lc, n, k);

    // Summary
    std::cout << "\n========================================" << std::endl;
    std::cout << "              Test Summary" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Encode/Decode:       " << (test1 ? "PASS" : "FAIL") << std::endl;
    std::cout << "Error Detection:     " << (test2 ? "PASS" : "FAIL") << std::endl;
    std::cout << "Error Correction:    " << (test3 ? "PASS" : "FAIL") << std::endl;
    std::cout << "Multiple Errors:     " << (test4 ? "PASS" : "FAIL") << std::endl;
    std::cout << "All Messages:        " << (test5 ? "PASS" : "FAIL") << std::endl;

    int total_passed = test1 + test2 + test3 + test4 + test5;
    std::cout << "\nTotal: " << total_passed << "/5 tests passed" << std::endl;
    std::cout << "========================================" << std::endl;

    return (total_passed == 5) ? 0 : 1;
}
