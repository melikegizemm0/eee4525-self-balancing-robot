import pybullet as p, time, traceback

try:
    p.connect(p.GUI)
    p.setGravity(0, 0, -9.81)
    p.setTimeStep(1/240)

    # Zemini kodla oluştur (plane.urdf gerekmiyor)
    ground = p.createCollisionShape(p.GEOM_PLANE)
    p.createMultiBody(0, ground)

    robot = p.loadURDF("robot.urdf", [0, 0, 0.14], p.getQuaternionFromEuler([0, 0.05, 0]))

    # Varsayılan hız motorlarını kapat, yoksa tekerlekler frenli kalır
    for j in (0, 1):
        p.setJointMotorControl2(robot, j, p.VELOCITY_CONTROL, force=0)

    for _ in range(240 * 5):
        p.stepSimulation()
        pos, orn = p.getBasePositionAndOrientation(robot)
        pitch = p.getEulerFromQuaternion(orn)[1]
        time.sleep(1/240)
    print("son eğim açısı (rad):", pitch)
except Exception:
    traceback.print_exc()
finally:
    input("Kapatmak için Enter'a basın...")
    p.disconnect()