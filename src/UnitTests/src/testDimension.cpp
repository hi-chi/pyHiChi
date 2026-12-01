#include "TestingUtility.h"

#include "Dimension.h"

using namespace pfc;


TEST(DimensionTest, Values) {
    ASSERT_EQ(static_cast<int>(Dimension::One), 1);
    ASSERT_EQ(static_cast<int>(Dimension::Two), 2);
    ASSERT_EQ(static_cast<int>(Dimension::Three), 3);
}
